// Runs Audapter's own LPFormantTracker over raw float32 16 kHz mono on stdin. args: order lift fn1 fn2
#include "mex.h"
#include "lpc_formant.h"
#include <cstring>
int main(int c,char**v){int order=atoi(v[1]),lift=atoi(v[2]);double f1=atof(v[3]),f2=atof(v[4]);const int fl=32,nd=5,ana=fl+2*(nd-1)*fl;
 CepstralPitchTrackerConfig pc; pc.activated=false; 
 LPFormantTracker t(order,16000,ana,1024,lift,4,1,.8,1,f1,f2,true,8,pc);
 std::vector<double> o(ana,0),p(ana,0);double last=0;float b[fl];double r[64],ph[64],bw[64],f[8];
 while(fread(b,4,fl,stdin)==fl){memmove(&o[0],&o[fl],(ana-fl)*8);memmove(&p[0],&p[fl],(ana-fl)*8);
  for(int i=0;i<fl;i++){o[ana-fl+i]=b[i];p[ana-fl+i]=b[i]-.98*last;last=b[i];}
  double s=0;for(int i=0;i<fl;i++)s+=o[(nd-1)*fl+i]*o[(nd-1)*fl+i];s=sqrt(s/fl);
  if(s>.005){t.procFrame(&p[0],s,r,ph,bw,f);printf("%f %f\n",f[0],f[1]);}else{t.postSupraThreshReset();printf("0 0\n");}}
}
