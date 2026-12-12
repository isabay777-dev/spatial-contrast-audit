// Frozen next-token scores for a finite synthetic alphabet. No network, no files beyond weights and stdout.
#include "llama.h"
#include "ggml-backend.h"
#include <cmath>
#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
using namespace std;
int main(int argc,char **argv){
 if(argc!=3)return 1;
 ggml_backend_load_all();llama_backend_init();
 auto par=llama_model_default_params();
 par.n_gpu_layers=stoi(argv[2]);par.use_mmap=true;
 auto *model=llama_model_load_from_file(argv[1],par);if(!model)return 2;
 auto voc=llama_model_get_vocab(model);
 auto ctxp=llama_context_default_params();
 ctxp.n_ctx=512;ctxp.n_batch=512;ctxp.n_ubatch=512;ctxp.n_threads=5;ctxp.n_threads_batch=6;
 auto *ctx=llama_init_from_model(model,ctxp);if(!ctx)return 3;
 auto tokenize=[&](string s,bool bos){
 vector<llama_token> t(512);
 int n=llama_tokenize(voc,s.c_str(),s.size(),t.data(),t.size(),bos,false);
 if(n<1||n>500){cerr<<"tokenization size "<<n<<endl;exit(4);}
 t.resize(n);return t;};
 vector<llama_token> labels;
 for(char c : string("ABCDE")){
 auto v=tokenize(string(1,c),false);
 cerr<<"choice "<<c<<" "<<v.size()<<" ids, last "<<v.back()<<endl;
 if(v.size()!=1)return 5;
 labels.push_back(v[0]);}
 cout<<"id\ttokens\tA\tB\tC\tD\tE"<<endl;
 string line;int i=0;
 while(getline(cin,line)){
 auto t=tokenize(line,true);
 llama_memory_clear(llama_get_memory(ctx),true);
 auto bt=llama_batch_get_one(t.data(),t.size());
 if(llama_decode(ctx,bt)!=0)return 6;
 float *l=llama_get_logits_ith(ctx,-1);if(!l)return 7;
 cout<<i++<<"\t"<<t.size();for(auto x:labels){if(!isfinite(l[x]))return 8;cout<<"\t"<<setprecision(9)<<l[x];}
 cout<<endl;
 }
 llama_free(ctx);llama_model_free(model);llama_backend_free();
 return 0;
}
