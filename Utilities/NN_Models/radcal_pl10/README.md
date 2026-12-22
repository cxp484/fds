# RadCal PL10 neural-network inference

Enable the embedded PL10 v2 model in the FDS radiation solver with:

```text
&RADI NNET_PL10=.TRUE., NNET_BATCH_SIZE=128 /
```

`NNET_BATCH_SIZE` is a positive integer, defaulting to 128. It sets the maximum
number of gas cells in each ONNX inference call per OpenMP thread. The final
partial batch uses its actual size. Set it to 1 for single-cell evaluation.
Solid cells are excluded.

ONNX Runtime uses one thread per inference call and sequential graph execution.
FDS provides MPI/OpenMP parallelism; disabling ONNX worker pools avoids automatic
CPU-affinity conflicts with scheduler or MPI CPU binding. Batch size controls the
number of cells per call, independently of the thread count.

The same batch size applies to NN predictions requested by
`DUMP_KAPPA_MODELS=.TRUE.`. When NN predictions are used only for comparison,
only gas cells above the dump temperature threshold (400 K) are evaluated.

The makefile build requires `ONNXRUNTIME_HOME` pointing to an ONNX Runtime
installation with `include/` and `lib/`. The PL10 v2 model is embedded in the
executable. Its inputs are raw physical values; its output is ln(kappa in
cm^-1), converted by the radiation solver to m^-1.
