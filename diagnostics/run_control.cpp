// Self-contained diagnostic wrapper around unmodified solve.cpp.
// Exposes explicit CLI selection of nx, ny, nz (including nz=1 2D controls),
// ppc, pert (including pert=0), guide (including guide=0), t_end (e.g. 300),
// dt_out (e.g. 0.12 for finely sampled histories), and seed_pair, without
// modifying any physics or numerical routine in solve.cpp.
//
// Compile in a directory containing solve.cpp extracted from data/solve.cpp.gz:
//   g++ -O3 -std=c++17 -fopenmp -I"$FFTW_INC" run_control.cpp -L"$FFTW_LIB" -lfftw3 -o run_control
//
// Usage:
//   ./run_control <label> <nx> <ny> <nz> <ppc> <pert> <guide> <t_end> <dt_out> <seed_pair> <out_json>
#include <bits/stdc++.h>
#include <omp.h>
#include <fftw3.h>
#define main solve_orig_main
#include "solve.cpp"
#undef main

static void write_snapshot(ostream& out, Sim& d, int st, double eb0, double et0, bool is_first) {
  double eb = 0.0, ee = 0.0, eb_kzpos = 0.0;
  for (int i = 0; i < d.nc; i++) {
    int kz = i % (d.nz / 2 + 1);
    double w = (kz == 0 || kz == d.nz / 2) ? 0.5 : 1.0;
    double e = 0.0, eef = 0.0;
    for (int c = 0; c < 3; c++) {
      e += w * norm(d.bk[i][c]);
      eef += w * norm(d.ek[i][c]);
    }
    eb += e;
    ee += eef;
    if (kz > 0) eb_kzpos += e;
  }
  double ebx = 0.0, eby = 0.0, ebz = 0.0;
  for (int i = 0; i < d.m; i++) {
    ebx += 0.5 * d.B[i].x * d.B[i].x / d.m;
    eby += 0.5 * d.B[i].y * d.B[i].y / d.m;
    ebz += 0.5 * d.B[i].z * d.B[i].z / d.m;
  }
  double ek_i = 0.0, ek_e = 0.0;
  for (auto& a : d.p[0]) ek_i += a.w * (d.gam(a.u) - 1.0) * d.mass(0) / d.m;
  for (auto& a : d.p[1]) ek_e += a.w * (d.gam(a.u) - 1.0) * d.mass(1) / d.m;
  double etot = eb + ee + ek_i + ek_e;

  // Sheet-averaged By(x) and Ez(x) at y = ny/4, and second sheet flux at y = 3*ny/4
  vector<double> by_avg(d.nx, 0.0);
  double flux1 = 0.0, lo1 = 1e50, hi1 = -1e50, ez_mean = 0.0;
  double flux2 = 0.0, lo2 = 1e50, hi2 = -1e50;
  for (int i = 0; i < d.nx; i++) {
    double by_row = 0.0, by_row2 = 0.0, ez_row = 0.0;
    for (int k = 0; k < d.nz; k++) {
      int j1 = d.id(i, d.ny / 4, k);
      int j2 = d.id(i, 3 * d.ny / 4, k);
      by_row += d.B[j1].y / d.nz;
      by_row2 += d.B[j2].y / d.nz;
      ez_row += d.E[j1].z / d.nz;
    }
    by_avg[i] = by_row;
    flux1 -= by_row * d.dx;
    flux2 -= by_row2 * d.dx;
    ez_mean += ez_row / d.nx;
    lo1 = min(lo1, flux1);
    hi1 = max(hi1, flux1);
    lo2 = min(lo2, flux2);
    hi2 = max(hi2, flux2);
  }
  double m_amp[3] = {0.0, 0.0, 0.0};
  for (int m = 1; m <= 3; m++) {
    double re = 0.0, im = 0.0;
    for (int i = 0; i < d.nx; i++) {
      double ang = 2.0 * M_PI * m * i / d.nx;
      re += by_avg[i] * cos(ang) * 2.0 / d.nx;
      im += by_avg[i] * sin(ang) * 2.0 / d.nx;
    }
    m_amp[m - 1] = sqrt(re * re + im * im);
  }

  double kx = 2.0 * M_PI / (d.nx * d.dx);
  if (!is_first) out << ",\n";
  out << "    {\"step\": " << st
      << ", \"t\": " << d.time
      << ", \"flux_range\": " << (hi1 - lo1)
      << ", \"flux_range_sheet2\": " << (hi2 - lo2)
      << ", \"flux_m1_2amp_over_kx\": " << (2.0 * m_amp[0] / kx)
      << ", \"By_m1_over_B0\": " << (m_amp[0] / d.B0)
      << ", \"By_m2_over_B0\": " << (m_amp[1] / d.B0)
      << ", \"By_m3_over_B0\": " << (m_amp[2] / d.B0)
      << ", \"Ez_sheet_mean\": " << ez_mean
      << ", \"Eb\": " << eb
      << ", \"Ee\": " << ee
      << ", \"Ek_i\": " << ek_i
      << ", \"Ek_e\": " << ek_e
      << ", \"Etot\": " << etot
      << ", \"dEb\": " << (eb - eb0)
      << ", \"dEtot\": " << (etot - et0)
      << ", \"ebx_real_over_eb0\": " << (ebx / eb0)
      << ", \"eby_real_over_eb0\": " << (eby / eb0)
      << ", \"ebz_real_over_eb0\": " << (ebz / eb0)
      << ", \"eb_kzpos_over_Eb\": " << (eb_kzpos / eb)
      << ", \"gaussErr\": " << d.gaussErr
      << ", \"divB\": " << d.divB << "}";
}

int main(int argc, char** argv) {
  if (argc != 12) {
    cerr << "Usage: " << argv[0]
         << " <label> <nx> <ny> <nz> <ppc> <pert> <guide> <t_end> <dt_out> <seed_pair> <out_json>\n";
    return 2;
  }
  string label = argv[1];
  int nx = atoi(argv[2]);
  int ny = atoi(argv[3]);
  int nz = atoi(argv[4]);
  int ppc = atoi(argv[5]);
  double pert = atof(argv[6]);
  double guide = atof(argv[7]);
  double t_end = atof(argv[8]);
  double dt_out = atof(argv[9]);
  int seed_pair = atoi(argv[10]);
  string out_path = argv[11];

  // Reconstruct Sim using unmodified solve.cpp initialize() with overridden geometry/params.
  // Seed matches Sim(8963, *, seed_pair, false): rng = 8963 * 987654ULL + seed_pair.
  Sim d(8963, 4, seed_pair, true);
  d.p[0].clear();
  d.p[1].clear();
  d.ks.clear();
  d.E.clear();
  d.B.clear();
  d.J.clear();
  d.rho.clear();
  d.ek.clear();
  d.bk.clear();
  d.jk.clear();
  d.zk.clear();
  d.buf.clear();
  #pragma omp critical(fft)
  {
    fftw_destroy_plan(d.pf);
    fftw_destroy_plan(d.pb);
  }
  d.nx = nx;
  d.ny = ny;
  d.nz = nz;
  d.ppc = ppc;
  d.dx = 0.125;
  d.dt = 0.04;
  d.B0 = 0.12;
  d.beta = 0.1;
  d.tau = 1.0;
  d.delta = 0.65;
  d.ns = 2.0;
  d.ratio = 25;
  d.guide = guide;
  d.pert = pert;
  d.imb = 0.0;
  d.wave = false;
  d.time = 0.0;
  d.rng.seed(8963ULL * 987654ULL + (unsigned long long)seed_pair);
  d.initialize(false);

  int total_steps = (int)llround(t_end / d.dt);
  int stride_steps = max(1, (int)llround(dt_out / d.dt));

  double eb0 = 0.0, ee0 = 0.0, eki0 = 0.0, eke0 = 0.0;
  for (int i = 0; i < d.nc; i++) {
    int kz = i % (d.nz / 2 + 1);
    double w = (kz == 0 || kz == d.nz / 2) ? 0.5 : 1.0;
    for (int c = 0; c < 3; c++) {
      eb0 += w * norm(d.bk[i][c]);
      ee0 += w * norm(d.ek[i][c]);
    }
  }
  for (auto& a : d.p[0]) eki0 += a.w * (d.gam(a.u) - 1.0) * d.mass(0) / d.m;
  for (auto& a : d.p[1]) eke0 += a.w * (d.gam(a.u) - 1.0) * d.mass(1) / d.m;
  double et0 = eb0 + ee0 + eki0 + eke0;
  double e_z0 = (nz == 1) ? 1.15 : 1.0;

  ofstream out(out_path);
  if (!out) {
    cerr << "Failed to open " << out_path << "\n";
    return 1;
  }
  out << setprecision(10);
  out << "{\n";
  out << "  \"label\": \"" << label << "\",\n";
  out << "  \"inputs\": {\"nx\": " << nx << ", \"ny\": " << ny << ", \"nz\": " << nz
      << ", \"ppc\": " << ppc << ", \"dx\": " << d.dx << ", \"dt\": " << d.dt
      << ", \"B0\": " << d.B0 << ", \"beta\": " << d.beta << ", \"Ti_Te\": " << d.tau
      << ", \"delta\": " << d.delta << ", \"ns\": " << d.ns << ", \"mi_me\": " << d.ratio
      << ", \"guide\": " << guide << ", \"pert\": " << pert
      << ", \"t_end\": " << (total_steps * d.dt)
      << ", \"dt_out\": " << (stride_steps * d.dt)
      << ", \"stride_steps\": " << stride_steps
      << ", \"total_steps\": " << total_steps
      << ", \"seed_pair\": " << seed_pair
      << ", \"rng_seed\": " << (8963ULL * 987654ULL + (unsigned long long)seed_pair)
      << ", \"e_z0_factor\": " << e_z0 << "},\n";
  out << "  \"series\": [\n";
  write_snapshot(out, d, 0, eb0, et0, true);
  for (int st = 1; st <= total_steps; st++) {
    d.step();
    if (st % stride_steps == 0 || st == total_steps) {
      write_snapshot(out, d, st, eb0, et0, false);
    }
  }
  out << "\n  ]\n}\n";
  out.close();
  cerr << "DONE " << label << " t=" << d.time << " steps=" << total_steps << "\n";
  return 0;
}
