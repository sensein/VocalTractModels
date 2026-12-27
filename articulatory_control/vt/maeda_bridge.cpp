// Runs S. Maeda's time-domain simulation of the vocal tract (vtsynth/vt_time.cpp in this repository, unchanged) on area functions, a glottal area, a lung pressure, and a velum opening given sample by sample.
#include "vtconf.h"
#include <vector>
struct eq_t { double s, w, x, S, W; };          // as td_linear_equation in vt_time.cpp
extern eq_t *eq; extern double Udc; extern constriction Ac; extern "C" {
// A, L: areas and lengths, N per sample; ag, ps, vel per sample; out: sound; aux: pressure in tube k, glottal flow, quasi-static flow
int maeda_run(int n, int N, int branch, const double *A, const double *L, const double *ag, const double *ps, const double *vel, int M, const double *An, const double *Ln, double fs, int over, double noise, int dyn, int nose, int sinus, int trachea, int wallrad, int loc, int k, double *out, double *aux) {
  smpfrq = fs; simfrq = fs * over; nvt = N; nbp = branch; std::vector<area_function> v(N), t(M + 1); afvt = v.data(); afnt = t.data(); nnc = 1; nnt = M + 1; sinus_pos = 6;
  vocal_tract = TIME_VARYING; dynamic_term = dyn; noise_source = noise > 0; noiseAmp = noise; noiseSourceLoc = loc; nasal_tract = nose; sinus_cavity = sinus; subGLTsystem = trachea; wall = YIELDING; rad_boundary = RL_CIRCUIT; wall_radiation = wallrad; nAcc = 0; lg = 1.4; xg = .3;
  for (int j = 0; j < M; j++) { t[j + 1].A = An[j]; t[j + 1].x = Ln[j]; } int d = 0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < N; j++) { v[j].A = A[i * N + j]; v[j].x = L[i * N + j]; } t[0].A = vel[i]; t[0].x = .5; Ag = ag[i]; Psub = ps[i];
    if (!i) d = vtt_ini(); eq[0].S = H2O_bar * Psub; out[i] = vtt_sim(); int q = 2 * (k + 2 + (trachea ? ntr : 0)); aux[3 * i] = eq[q].x; aux[3 * i + 1] = eq[q - 1].x; aux[3 * i + 2] = Udc; }
  vtt_term(); return d; }
}
