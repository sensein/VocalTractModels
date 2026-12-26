// Maeda's time-domain vocal tract simulation (vtsynth/vt_time.cpp) behind three
// functions that a web page can call. No change to the original file.
#include <math.h>
#include <stdlib.h>
#include "vtconf.h"
static float phase = 0, f0 = 120, peak = .2f, rest = 0, smooth = 0, tract[64][2]; static bool ready = false;
extern "C" {
  float *area() { return &tract[0][0]; }                                      // pairs of area (cm2) and length (cm), glottis to lips
  void control(float pitch, float amplitude, float opening, float pressure) { f0 = pitch; peak = amplitude; rest = opening; Psub = pressure; }
  void setup(float rate, int factor, int sections) {
    smpfrq = rate; simfrq = rate * factor; nvt = sections; nbp = 9; vocal_tract = TIME_VARYING; nasal_tract = OFF; wall = YIELDING; rad_boundary = RL_CIRCUIT; wall_radiation = OFF; noise_source = ON; noiseAmp = .5 * 2e-8;
    if (ready) vtt_term(); afvt = (area_function *)tract; vtt_ini(); ready = true; phase = smooth = 0;
  }
  void run(float *out, int n) {                                               // glottal area after Fant, as in vcv_lib.cpp
    for (int i = 0; i < n; i++) {
      phase += f0 / smpfrq; if (phase >= 1) phase -= 1; const float o = .4f, k = .2f; float g = 0; const float b = 1 / (1 - cosf(3.1415927f * k / o));
      if (phase < o) g = .5f * peak * (1 - cosf(3.1415927f * phase / o)); else if (phase < o + k) g = peak * (1 - b + b * cosf(3.1415927f * (phase - o) / o));
      Ag = (g + rest + .8f * smooth) / 1.8f; smooth = Ag; out[i] = vtt_sim();
    }
  }
}
