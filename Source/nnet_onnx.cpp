/* Minimal C ABI wrapper for embedded ONNX Runtime models. */

#include <algorithm>
#include <array>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

#ifdef WITH_ONNX_RUNTIME
#include <onnxruntime_cxx_api.h>
#endif

namespace {

void set_error(char *destination, int destination_length, const std::string &message)
{
  if (destination == nullptr || destination_length <= 0) return;
  const std::size_t count = std::min(message.size(), static_cast<std::size_t>(destination_length - 1));
  std::memcpy(destination, message.data(), count);
  destination[count] = '\0';
}

#ifdef WITH_ONNX_RUNTIME

struct NNetSession {
  Ort::Env environment{ORT_LOGGING_LEVEL_WARNING, "FDS"};
  Ort::SessionOptions options;
  std::unique_ptr<Ort::Session> session;
  std::string input_name, output_name;
  int input_count = 0, output_count = 0;
};

void get_dimensions(Ort::Session &session, int &input_count, int &output_count)
{
  if (session.GetInputCount() != 1 || session.GetOutputCount() != 1) {
    throw std::runtime_error("The ONNX model must have one input and one output.");
  }
  const auto input_shape = session.GetInputTypeInfo(0).GetTensorTypeAndShapeInfo().GetShape();
  const auto output_shape = session.GetOutputTypeInfo(0).GetTensorTypeAndShapeInfo().GetShape();
  if (input_shape.size() != 2 || output_shape.size() != 2 || input_shape[1] <= 0 || output_shape[1] <= 0) {
    throw std::runtime_error("ONNX tensors must have shape [batch, width].");
  }
  input_count = static_cast<int>(input_shape[1]);
  output_count = static_cast<int>(output_shape[1]);
}

#endif

} // namespace

extern "C" int nnet_onnx_create_embedded(const char *model_name,
                                           void **session_handle, int *input_count, int *output_count,
                                           float *output_scale_to_fds, char *error_message, int error_length)
{
  if (session_handle == nullptr || input_count == nullptr || output_count == nullptr ||
      output_scale_to_fds == nullptr || model_name == nullptr) {
    set_error(error_message, error_length, "Invalid embedded-model arguments.");
    return 1;
  }
  *session_handle = nullptr;
  *input_count = 0;
  *output_count = 0;
  *output_scale_to_fds = 1.0f;

  if (std::strcmp(model_name, "radcal_pl10/radcal_pl10_v1") != 0) {
    set_error(error_message, error_length, "Requested neural-network model is not embedded in this executable.");
    return 1;
  }

#ifdef WITH_ONNX_RUNTIME
  try {
    auto wrapper = std::make_unique<NNetSession>();
    // FDS supplies MPI/OpenMP parallelism. Avoid ONNX worker pools and automatic
    // CPU affinity, which can conflict with scheduler or MPI CPU binding.
    wrapper->options.SetIntraOpNumThreads(1);
    wrapper->options.SetInterOpNumThreads(1);
    wrapper->options.SetExecutionMode(ExecutionMode::ORT_SEQUENTIAL);
    wrapper->session = std::make_unique<Ort::Session>(wrapper->environment, radcal_pl10_v1_onnx,
                                                       static_cast<std::size_t>(radcal_pl10_v1_onnx_len), wrapper->options);
    get_dimensions(*wrapper->session, wrapper->input_count, wrapper->output_count);

    Ort::AllocatorWithDefaultOptions allocator;
    wrapper->input_name = wrapper->session->GetInputNameAllocated(0, allocator).get();
    wrapper->output_name = wrapper->session->GetOutputNameAllocated(0, allocator).get();
    *input_count = wrapper->input_count;
    *output_count = wrapper->output_count;
    *output_scale_to_fds = 1.0f;  // PL10 v1 emits ln(kappa in cm^-1); radi.f90 converts to m^-1.
    *session_handle = wrapper.release();
    return 0;
  } catch (const std::exception &error) {
    set_error(error_message, error_length, error.what());
    return 1;
  }
#else
  set_error(error_message, error_length, "ONNX Runtime support is not enabled in this FDS executable.");
  return 1;
#endif
}

extern "C" int nnet_onnx_run(void *session_handle, const float *features, int n_rows,
                               float *output, char *error_message, int error_length)
{
  if (session_handle == nullptr || features == nullptr || output == nullptr || n_rows <= 0) {
    set_error(error_message, error_length, "Invalid ONNX evaluation arguments.");
    return 1;
  }

#ifdef WITH_ONNX_RUNTIME
  try {
    auto *wrapper = static_cast<NNetSession *>(session_handle);
    const std::array<int64_t, 2> input_shape = {n_rows, wrapper->input_count};
    const std::array<int64_t, 2> output_shape = {n_rows, wrapper->output_count};
    const auto memory_info = Ort::MemoryInfo::CreateCpu(OrtArenaAllocator, OrtMemTypeDefault);
    auto input_tensor = Ort::Value::CreateTensor<float>(memory_info, const_cast<float *>(features),
      static_cast<std::size_t>(n_rows)*wrapper->input_count, input_shape.data(), input_shape.size());
    auto output_tensor = Ort::Value::CreateTensor<float>(memory_info, output,
      static_cast<std::size_t>(n_rows)*wrapper->output_count, output_shape.data(), output_shape.size());
    const char *input_names[] = {wrapper->input_name.c_str()};
    const char *output_names[] = {wrapper->output_name.c_str()};
    wrapper->session->Run(Ort::RunOptions{nullptr}, input_names, &input_tensor, 1, output_names, &output_tensor, 1);
    return 0;
  } catch (const std::exception &error) {
    set_error(error_message, error_length, error.what());
    return 1;
  }
#else
  set_error(error_message, error_length, "ONNX Runtime support is not enabled in this FDS executable.");
  return 1;
#endif
}

extern "C" void nnet_onnx_destroy(void *session_handle)
{
#ifdef WITH_ONNX_RUNTIME
  delete static_cast<NNetSession *>(session_handle);
#else
  (void)session_handle;
#endif
}
