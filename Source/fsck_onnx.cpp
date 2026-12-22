// Named embedded or file-based ONNX session for the FSCK v1 contract: raw physical inputs -> ln(kappa).
#include <onnxruntime_cxx_api.h>
#include "fsck_embedded_models.h"
#include <algorithm>
#include <cstring>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
struct Session {
  Ort::Env env{ORT_LOGGING_LEVEL_WARNING, "FDS_FSCK"};
  Ort::SessionOptions options;
  std::unique_ptr<Ort::Session> model;
  std::string input, output;
  bool use_pava=false;
};
void message(char *out, int capacity, const char *text) {
  if (capacity <= 0) return;
  const auto n = std::min(std::strlen(text), static_cast<size_t>(capacity-1));
  std::memcpy(out,text,n); out[n]='\0';
}
void validate(const Ort::TypeInfo &info, int width) {
  auto tensor=info.GetTensorTypeAndShapeInfo();
  const auto shape=tensor.GetShape();
  if (tensor.GetElementType()!=ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT || shape.size()!=2 ||
      (shape[0]!=-1 && shape[0]!=1) || shape[1]!=width)
    throw std::runtime_error("FSCK requires float32 [batch,7] input and [batch,32] output");
}
}
extern "C" int fds_fsck_onnx_open(const char *path, void **handle, char *error, int capacity) {
  *handle=nullptr;
  try {
    auto s=std::make_unique<Session>();
    s->use_pava=std::strcmp(path,"fsck/fsck_model_v1")==0 ||
                std::filesystem::u8path(path).filename()=="fsck_model_v1.onnx";
    s->options.SetIntraOpNumThreads(1);
    // The named models are embedded at build time, as in radcal_NN.
    const unsigned char *bytes=nullptr;
    size_t length=0;
    if (std::strcmp(path,"fsck/fsck_model_v1")==0) {
      bytes=fsck_model_v1_onnx; length=sizeof(fsck_model_v1_onnx);
    } else if (std::strcmp(path,"fsck/fsck_model_v2")==0) {
      bytes=fsck_model_v2_onnx; length=sizeof(fsck_model_v2_onnx);
    } else if (std::strcmp(path,"fsck/fsck_model_v3")==0) {
      bytes=fsck_model_v3_onnx; length=sizeof(fsck_model_v3_onnx);
    } else if (std::strcmp(path,"fsck/fsck_model_v4")==0) {
      bytes=fsck_model_v4_onnx; length=sizeof(fsck_model_v4_onnx);
    }
    if (bytes) {
      s->model=std::make_unique<Ort::Session>(s->env,bytes,length,s->options);
    } else {
      // Explicit .onnx paths retain support for replacement/exported models.
      const std::string filename(path);
      if (filename.size()<5 || filename.substr(filename.size()-5)!=".onnx")
        throw std::runtime_error("Unknown FSCK model name; use fsck/fsck_model_v1, fsck/fsck_model_v2, fsck/fsck_model_v3, or fsck/fsck_model_v4");
#ifdef _WIN32
      std::wstring wide=std::filesystem::u8path(path).wstring();
      s->model=std::make_unique<Ort::Session>(s->env,wide.c_str(),s->options);
#else
      s->model=std::make_unique<Ort::Session>(s->env,path,s->options);
#endif
    }
    if (s->model->GetInputCount()!=1 || s->model->GetOutputCount()!=1)
      throw std::runtime_error("FSCK model must have one input and one output");
    validate(s->model->GetInputTypeInfo(0),7);
    validate(s->model->GetOutputTypeInfo(0),32);
    Ort::AllocatorWithDefaultOptions allocator;
    s->input=s->model->GetInputNameAllocated(0,allocator).get();
    s->output=s->model->GetOutputNameAllocated(0,allocator).get();
    *handle=s.release();
    return 0;
  } catch (const std::exception &e) { message(error,capacity,e.what()); return 1; }
}
extern "C" int fds_fsck_onnx_run_batch(void *handle, const float *features, float *result, int count,
                                      char *error, int capacity) {
  try {
    auto *s=static_cast<Session *>(handle);
    if (!s) throw std::runtime_error("FSCK ONNX session is not initialized");
    if (count < 1) throw std::runtime_error("FSCK NN batch count must be positive");
    const int64_t shape[2]={count,7};
    auto memory=Ort::MemoryInfo::CreateCpu(OrtArenaAllocator,OrtMemTypeDefault);
    auto input=Ort::Value::CreateTensor<float>(memory,const_cast<float *>(features),size_t(count)*7,shape,2);
    const char *in=s->input.c_str(), *out=s->output.c_str();
    auto outputs=s->model->Run(Ort::RunOptions{nullptr},&in,&input,1,&out,1);
    if (!outputs[0].IsTensor() || outputs[0].GetTensorTypeAndShapeInfo().GetElementCount()!=size_t(count)*32)
      throw std::runtime_error("FSCK ONNX output must contain 32 values per cell");
    std::copy_n(outputs[0].GetTensorData<float>(),size_t(count)*32,result);
    return 0;
  } catch (const std::exception &e) { message(error,capacity,e.what()); return 1; }
}
extern "C" int fds_fsck_onnx_run(void *handle, const float *features, float *result, char *error, int capacity) {
  return fds_fsck_onnx_run_batch(handle,features,result,1,error,capacity);
}
extern "C" int fds_fsck_onnx_uses_pava(void *handle) {
  auto *s=static_cast<Session *>(handle);
  return s && s->use_pava ? 1 : 0;
}
extern "C" void fds_fsck_onnx_close(void *handle) { delete static_cast<Session *>(handle); }
