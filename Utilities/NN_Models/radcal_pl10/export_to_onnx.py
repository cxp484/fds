#!/usr/bin/env python3
"""Export the RadCal PL10 v1 model (6 -> 32 -> 64 -> 128 -> 1) to ONNX.

Feed raw [temperature_K, x_co2, x_h2o, x_co, x_c2h4, soot_fv]. The graph
contains log10 concentration transforms and z-score normalization and returns
ln(kappa in cm^-1). FDS converts its output with 100*exp(output) to m^-1.
Requires PyTorch and ONNX. Only the packaged full-model architecture is supported.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import onnx
import torch
from torch import nn

FEATURES = ["TEMPERATURE_K", "CO2", "H2O", "CO", "C2H4", "SOOT"]


class LogInputLayer(nn.Module):
    """Concentration transform embedded in the serialized model."""

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        transformed = torch.log10(torch.clamp(values, min=0) + self.eps)
        return torch.where(self.log_mask, transformed, values)


class NormalizationLayer(nn.Module):
    """Z-score normalization embedded in the serialized model."""

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return (values - self.mean) / self.std


class RegressionModel(nn.Module):
    """Compatibility class for the serialized logarithmic PL10 network."""

    def forward(self, raw: torch.Tensor) -> torch.Tensor:
        return self.mlp(self.normalization(self.log_input(raw)))


def load_model(path: Path) -> RegressionModel:
    # The checkpoint was saved with these classes in __main__. Map those names
    # explicitly, without allowing arbitrary pickle globals to execute.
    allowed = [(RegressionModel, "__main__.RegressionModel"),
               (LogInputLayer, "__main__.LogInputLayer"),
               (NormalizationLayer, "__main__.NormalizationLayer"),
               nn.Sequential, nn.Linear, nn.ReLU]
    with torch.serialization.safe_globals(allowed):
        model = torch.load(path, map_location="cpu", weights_only=True)
    if not isinstance(model, RegressionModel):
        raise ValueError("Expected a serialized PL10 RegressionModel")
    if not isinstance(model.log_input, LogInputLayer) or not isinstance(model.normalization, NormalizationLayer):
        raise ValueError("Expected embedded log-input and normalization layers")
    expected = [(6, 32), (32, 64), (64, 128), (128, 1)]
    if len(model.mlp) != 7 or any(not isinstance(model.mlp[i], nn.ReLU) for i in (1, 3, 5)):
        raise ValueError("Expected three ReLU hidden layers")
    for layer, shape in zip(model.mlp[::2], expected):
        if not isinstance(layer, nn.Linear) or (layer.in_features, layer.out_features) != shape:
            raise ValueError("Expected the 6 -> 32 -> 64 -> 128 -> 1 architecture")
    if list(model.feature_names) != FEATURES or not model.train_ln_kappa or not model.log_transform_inputs:
        raise ValueError("Checkpoint input order or logarithmic transforms do not match PL10")
    if model.output_activation is not None:
        raise ValueError("PL10 requires an untransformed ln(kappa) output")
    if model.log_input.log_mask.tolist() != [False, True, True, True, True, True]:
        raise ValueError("Only the five concentration inputs may be log transformed")
    return model.eval()


def main() -> None:
    directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, default=directory / "nn_radcal_pl10_v1.pt")
    parser.add_argument("--onnx", type=Path, default=directory / "radcal_pl10_v1.onnx")
    parser.add_argument("--manifest", type=Path, default=directory / "radcal_pl10_v1.json")
    parser.add_argument("--opset", type=int, default=14)
    args = parser.parse_args()
    model = load_model(args.checkpoint)
    example = torch.tensor([[1000., 0.10, 0.10, 0.01, 0.00, 1.e-5]], dtype=torch.float32)
    args.onnx.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    with torch.inference_mode():
        reference = model(example)
        torch.onnx.export(model, example, args.onnx, opset_version=args.opset,
                          input_names=["input"], output_names=["output"],
                          dynamic_axes={"input": {0: "batch_size"}, "output": {0: "batch_size"}},
                          dynamo=False)
    onnx.checker.check_model(str(args.onnx))
    # Keep the packaged training documentation when exporting the packaged model.
    # Do not attach its training metrics to a different checkpoint.
    packaged = directory / "nn_radcal_pl10_v1.pt"
    same_checkpoint = args.checkpoint.read_bytes() == packaged.read_bytes()
    metadata_path = directory / "radcal_pl10_v1.json"
    metadata = json.loads(metadata_path.read_text()) if same_checkpoint else {}
    metadata.setdefault("model_info", {}).update(
        name="RADCAL Neural Network Regressor", model_id="radcal-pl10", model_version="1.0.0",
        model_file=args.onnx.name, sha256=hashlib.sha256(args.onnx.read_bytes()).hexdigest())
    metadata["input"] = dict(shape=["batch_size", 6], tensor_name="input", features=FEATURES,
                             dtype="float32", units=["K"] + ["mole_fraction"]*4 + ["volume_fraction"],
                             note="Feed raw physical units; transformations are embedded in the graph.")
    metadata["output"] = dict(shape=["batch_size", 1], tensor_name="output", dtype="float32",
                              name="ln(KAPPA_10CM_CM-1)", fds_conversion="100*exp(output)", fds_units="m^-1")
    metadata.setdefault("normalization", {}).update(mean=model.normalization.mean.tolist(),
        variance=model.normalization.variance.tolist(), std=model.normalization.std.tolist(),
        formula="(x - mean) / std", applied_after="input_transform", baked_into_graph=True)
    metadata.setdefault("input_transform", {}).update(log_transform_inputs=True,
        log_mask=model.log_input.log_mask.tolist(), log_eps=model.log_input.eps.tolist(),
        formula="log10(clamp(x, min=0) + eps) on masked columns, identity elsewhere", baked_into_graph=True)
    metadata.setdefault("target_transform", {}).update(train_ln_kappa=True, inverse="kappa = exp(output)",
        model_output="ln(KAPPA_10CM_CM-1)", kappa_zero_value=float(model.kappa_zero_value))
    count = sum(p.numel() for p in model.parameters())
    metadata.setdefault("architecture", {}).update(hidden_layers=[32, 64, 128], total_parameters=count,
        trainable_parameters=sum(p.numel() for p in model.parameters() if p.requires_grad))
    metadata["files"] = dict(pytorch_model=args.checkpoint.name, onnx_model=args.onnx.name,
                             onnx_external_data=None, onnx_opset=args.opset, json_metadata=args.manifest.name)
    args.manifest.write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Exported {args.onnx}; metadata: {args.manifest}")
    print(f"Example: ln(kappa_cm^-1)={reference.item():.8e}; kappa_m^-1={100*reference.exp().item():.8e}")


if __name__ == "__main__":
    main()
