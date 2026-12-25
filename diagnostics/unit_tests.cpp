// Self-contained unit and differential audit tests for unmodified solve.cpp.
// Compile in a directory containing solve.cpp extracted from data/solve.cpp.gz:
//   g++ -O3 -std=c++17 -fopenmp -I"$FFTW_INC" unit_tests.cpp -L"$FFTW_LIB" -lfftw3 -o unit_tests
// Emits JSON to stdout (or to argv[1] if provided).
#include <bits/stdc++.h>
#include <omp.h>
#include <fftw3.h>
#define main solve_orig_main
#include "solve.cpp"
#undef main

int main(int argc, char** argv) {
  ostream* outp = &cout;
  ofstream fout;
  if (argc > 1) {
    fout.open(argv[1]);
    if (!fout) {
      cerr << "Failed to open output file: " << argv[1] << "\n";
      return 1;
    }
    outp = &fout;
  }
  ostream& out = *outp;
  out << setprecision(12);

  out << "{\n";
  out << "  \"schema\": \"pc-8963-unit-tests-v1\",\n";
  out << "  \"solver\": \"data/solve.cpp.gz\",\n";

  // Test 1: Relativistic 1-particle Boris cyclotron motion (uniform B=(0,0,1), E=0)
  out << "  \"boris_cyclotron\": {\n";
  {
    V B0v{0.0, 0.0, 1.0};
    double m = 1.0 / 25.0, q = -1.0;
    V u0{3.0, 0.0, 0.0};
    double g0 = sqrt(1.0 + sq(u0));
    double omega_c = fabs(q) * 1.0 / (m * g0);
    double T_c = 2.0 * M_PI / omega_c;
    out << "    \"inputs\": {\"B\": [0, 0, 1], \"E\": [0, 0, 0], \"m\": " << m
        << ", \"q\": " << q << ", \"u0\": [3, 0, 0], \"gamma0\": " << g0
        << ", \"T_c\": " << T_c << ", \"N_list\": [40, 80, 160, 320]},\n";
    out << "    \"runs\": [\n";
    double prev_err = 0.0;
    int idx = 0;
    for (int N : {40, 80, 160, 320}) {
      double dt1 = T_c / N;
      V u = u0;
      double h = dt1 * q / (2.0 * m);
      for (int s = 0; s < N; s++) {
        V t = B0v * (h / sqrt(1.0 + sq(u)));
        V mid = u + u.cross(t);
        u = u + mid.cross(t) * (2.0 / (1.0 + sq(t)));
      }
      double dg = fabs(sqrt(1.0 + sq(u)) - g0) / g0;
      double err = sqrt(sq(u - u0)) / sqrt(sq(u0));
      double ratio = prev_err > 0.0 ? prev_err / err : 0.0;
      out << "      {\"N\": " << N << ", \"dt\": " << dt1
          << ", \"rel_du_err\": " << err
          << ", \"rel_dgamma_err\": " << dg
          << ", \"conv_ratio\": " << ratio << "}" << (idx < 3 ? "," : "") << "\n";
      prev_err = err;
      idx++;
    }
    double dt_sign = 1e-4, h_sign = dt_sign * q / (2.0 * m);
    V u = u0, t = B0v * (h_sign / g0), mid = u + u.cross(t);
    u = u + mid.cross(t) * (2.0 / (1.0 + sq(t)));
    out << "    ],\n";
    out << "    \"rotation_sign_check\": {\"dt\": " << dt_sign
        << ", \"u_y_after_1step\": " << u.y << ", \"expect_positive\": true}\n";
  }
  out << "  },\n";

  // Test 2: Ion E x B drift (E=(0,0.05,0), B=(0,0,1), 2000 steps, dt=0.01)
  out << "  \"exb_drift\": {\n";
  {
    V Ev{0.0, 0.05, 0.0}, Bv{0.0, 0.0, 1.0};
    double dt2 = 0.01, qi = 1.0, mi = 1.0;
    int Ns = 2000;
    V ui{0.05, 0.0, 0.0};
    V sumv{0.0, 0.0, 0.0};
    for (int s = 0; s < Ns; s++) {
      double hi = dt2 * qi / (2.0 * mi);
      V minus = ui + Ev * hi;
      V tv = Bv * (hi / sqrt(1.0 + sq(minus)));
      V mm = minus + minus.cross(tv);
      ui = minus + mm.cross(tv) * (2.0 / (1.0 + sq(tv))) + Ev * hi;
      sumv = sumv + ui * (1.0 / sqrt(1.0 + sq(ui)));
    }
    out << "    \"inputs\": {\"E\": [0, 0.05, 0], \"B\": [0, 0, 1], \"q\": " << qi
        << ", \"m\": " << mi << ", \"u0\": [0.05, 0, 0], \"dt\": " << dt2
        << ", \"n_steps\": " << Ns << "},\n";
    out << "    \"vx_mean\": " << sumv.x / Ns
        << ", \"vy_mean\": " << sumv.y / Ns
        << ", \"vz_mean\": " << sumv.z / Ns
        << ", \"vx_expected\": 0.05,\n";
    out << "    \"vx_abs_err\": " << fabs(sumv.x / Ns - 0.05) << "\n";
  }
  out << "  },\n";

  // Test 3: Exact vacuum spectral Maxwell plane wave (k = kx, 100 steps)
  out << "  \"vacuum_wave\": {\n";
  {
    Sim s(8963, 0, 0, true);
    s.p[0].clear();
    s.p[1].clear();
    fill(s.ek.begin(), s.ek.end(), W{});
    fill(s.bk.begin(), s.bk.end(), W{});
    double kx = 2.0 * M_PI / (s.nx * s.dx);
    int idx = -1;
    for (int i = 0; i < s.nc; i++) {
      if (fabs(s.ks[i].k.x - kx) < 1e-12 &&
          fabs(s.ks[i].k.y) < 1e-12 &&
          fabs(s.ks[i].k.z) < 1e-12) {
        idx = i;
        break;
      }
    }
    double A = 0.1;
    s.ek[idx] = W{0.0, A, 0.0};
    s.bk[idx] = W{0.0, 0.0, A};
    s.materialize();
    int nsteps = 100;
    double phase_expected = kx * nsteps * s.dt;
    C e_init = s.ek[idx].y;
    for (int st = 0; st < nsteps; st++) s.step();
    C e_final = s.ek[idx].y;
    C ratio = e_final / e_init;
    C expected = exp(I * (-phase_expected));
    out << "    \"inputs\": {\"grid\": [" << s.nx << ", " << s.ny << ", " << s.nz
        << "], \"dx\": " << s.dx << ", \"dt\": " << s.dt
        << ", \"kx\": " << kx << ", \"amplitude\": " << A
        << ", \"n_steps\": " << nsteps << "},\n";
    out << "    \"amp_ratio\": " << abs(ratio)
        << ", \"phase_err_vs_exp_minus_ikT\": " << abs(ratio - expected)
        << ", \"gaussErr\": " << s.gaussErr
        << ", \"divB\": " << s.divB << "\n";
  }
  out << "  },\n";

  // Test 4: Time-step refinement on PC-8963 small grid (32x16x4, ppc=4, pert=0.12, t_end=1.6)
  out << "  \"dt_refinement\": {\n";
  {
    double f_vals[3], eb_vals[3], et_vals[3], t_vals[3], g_vals[3], db_vals[3];
    int step_vals[3];
    double dt_vals[3];
    for (int r = 0; r < 3; r++) {
      Sim s(8963, 4, 0, true);
      int steps = 40 * (1 << r);
      if (r > 0) {
        s.dt = 0.04 / (1 << r);
        for (auto& mk : s.ks) {
          mk.si = sin(mk.h * s.dt);
          mk.co = cos(mk.h * s.dt);
        }
      }
      for (int st = 0; st < steps; st++) s.step();
      double flux = 0.0, lo = 1e50, hi = -1e50;
      for (int i = 0; i < s.nx; i++) {
        for (int k = 0; k < s.nz; k++) {
          int j = s.id(i, s.ny / 4, k);
          flux -= s.B[j].y * s.dx / s.nz;
        }
        lo = min(lo, flux);
        hi = max(hi, flux);
      }
      double eb = 0.0, ee = 0.0, ek = 0.0;
      for (int i = 0; i < s.nc; i++) {
        int kz = i % (s.nz / 2 + 1);
        double w = (kz == 0 || kz == s.nz / 2) ? 0.5 : 1.0;
        for (int d = 0; d < 3; d++) {
          eb += w * norm(s.bk[i][d]);
          ee += w * norm(s.ek[i][d]);
        }
      }
      for (int sp = 0; sp < 2; sp++)
        for (auto& a : s.p[sp]) ek += a.w * (s.gam(a.u) - 1.0) * s.mass(sp) / s.m;
      step_vals[r] = steps;
      dt_vals[r] = s.dt;
      t_vals[r] = s.time;
      f_vals[r] = hi - lo;
      eb_vals[r] = eb;
      et_vals[r] = eb + ee + ek;
      g_vals[r] = s.gaussErr;
      db_vals[r] = s.divB;
    }
    double d01 = fabs(f_vals[0] - f_vals[1]);
    double d12 = fabs(f_vals[1] - f_vals[2]);
    out << "    \"inputs\": {\"pc\": 8963, \"case\": 4, \"seed_pair\": 0, \"small\": true"
        << ", \"grid\": [32, 16, 4], \"ppc\": 4, \"pert\": 0.12, \"t_end\": 1.6"
        << ", \"dt_base\": 0.04, \"steps_base\": 40},\n";
    out << "    \"runs\": [\n";
    for (int r = 0; r < 3; r++) {
      out << "      {\"divisor\": " << (1 << r)
          << ", \"dt\": " << dt_vals[r]
          << ", \"steps\": " << step_vals[r]
          << ", \"t\": " << t_vals[r]
          << ", \"flux_range\": " << f_vals[r]
          << ", \"Eb\": " << eb_vals[r]
          << ", \"Etot\": " << et_vals[r]
          << ", \"gaussErr\": " << g_vals[r]
          << ", \"divB\": " << db_vals[r] << "}" << (r < 2 ? "," : "") << "\n";
    }
    out << "    ],\n";
    out << "    \"abs_diff_dt_minus_dt2\": " << d01
        << ", \"abs_diff_dt2_minus_dt4\": " << d12
        << ", \"conv_ratio\": " << (d01 / d12) << "\n";
  }
  out << "  },\n";

  // Test 5: Harris t=0 neutrality and J_z profile (small grid, case=0, ppc=4)
  out << "  \"harris_equilibrium_t0\": {\n";
  {
    Sim s0(8963, 4, 0, true);
    double max_jz_err = 0.0, max_rho = 0.0, max_curl = 0.0;
    fill(s0.J.begin(), s0.J.end(), V{});
    fill(s0.rho.begin(), s0.rho.end(), 0.0);
    for (int sp = 0; sp < 2; sp++) {
      for (auto& a : s0.p[sp]) {
        double q = sp ? -1.0 : 1.0;
        V v = a.u * (1.0 / s0.gam(a.u));
        s0.cic(a.x, [&](int j, double w) {
          s0.J[j] = s0.J[j] + v * (q * a.w * w);
          s0.rho[j] += q * a.w * w;
        });
      }
    }
    for (int i = 0; i < s0.m; i++) max_rho = max(max_rho, fabs(s0.rho[i]));
    double ky = 2.0 * M_PI / (s0.ny * s0.dx);
    for (int j = 0; j < s0.ny; j++) {
      double jz_mean = 0.0;
      for (int i = 0; i < s0.nx; i++)
        for (int k = 0; k < s0.nz; k++)
          jz_mean += s0.J[s0.id(i, j, k)].z / (s0.nx * s0.nz);
      double y = ky * j * s0.dx;
      double a = 1.0 - pow(tanh(cos(y) / (ky * s0.delta)), 2);
      double curlB_z = s0.B0 * sin(y) * a / s0.delta;
      max_curl = max(max_curl, fabs(curlB_z));
      max_jz_err = max(max_jz_err, fabs(jz_mean - curlB_z));
    }
    double jz_sheet = 0.0;
    for (int i = 0; i < s0.nx; i++)
      for (int k = 0; k < s0.nz; k++)
        jz_sheet += s0.J[s0.id(i, s0.ny / 4, k)].z / (s0.nx * s0.nz);
    double analytic_jz = s0.B0 / s0.delta;
    out << "    \"inputs\": {\"pc\": 8963, \"case\": 4, \"seed_pair\": 0, \"small\": true"
        << ", \"grid\": [" << s0.nx << ", " << s0.ny << ", " << s0.nz
        << "], \"ppc\": " << s0.ppc << ", \"B0\": " << s0.B0
        << ", \"delta\": " << s0.delta << "},\n";
    out << "    \"max_abs_rho\": " << max_rho
        << ", \"max_abs_curlB_z\": " << max_curl
        << ", \"max_abs_Jz_minus_curlB_z\": " << max_jz_err
        << ", \"Jz_sheet_mean\": " << jz_sheet
        << ", \"Jz_sheet_analytic_B0_over_delta\": " << analytic_jz
        << ", \"Jz_sheet_rel_offset\": " << fabs(jz_sheet - analytic_jz) / analytic_jz << "\n";
  }
  out << "  },\n";

  // Test 6: Filtered charge-continuity residual (small grid, 10 steps, evaluating steps 2..10)
  out << "  \"continuity_residual\": {\n";
  {
    Sim s(8963, 4, 0, true);
    double max_cont = 0.0, max_drho = 0.0, max_divj = 0.0;
    vector<double> rho_prev;
    for (int st = 0; st < 10; st++) {
      rho_prev = s.rho;
      s.step();
      if (st == 0) continue;
      s.buf = rho_prev;
      fftw_execute(s.pf);
      vector<C> rk_prev(s.nc);
      for (int i = 0; i < s.nc; i++) rk_prev[i] = s.zk[i] * (s.ks[i].f / s.m);
      s.buf = s.rho;
      fftw_execute(s.pf);
      for (int i = 0; i < s.nc; i++) {
        C rk_cur = s.zk[i] * (s.ks[i].f / s.m);
        C drho_dt = (rk_cur - rk_prev[i]) / s.dt;
        C divj = I * s.ks[i].k.dot(s.jk[i]);
        max_cont = max(max_cont, abs(drho_dt + divj));
        max_drho = max(max_drho, abs(drho_dt));
        max_divj = max(max_divj, abs(divj));
      }
    }
    out << "    \"inputs\": {\"pc\": 8963, \"case\": 4, \"seed_pair\": 0, \"small\": true"
        << ", \"grid\": [" << s.nx << ", " << s.ny << ", " << s.nz
        << "], \"ppc\": " << s.ppc << ", \"dt\": " << s.dt
        << ", \"n_steps\": 10, \"evaluated_steps\": \"2..10\"},\n";
    out << "    \"max_abs_drho_dt_plus_ik_dot_Jk\": " << max_cont
        << ", \"max_abs_drho_dt\": " << max_drho
        << ", \"max_abs_ik_dot_Jk\": " << max_divj
        << ", \"rel_resid\": " << max_cont / max(1e-30, max_divj) << "\n";
  }
  out << "  }\n";
  out << "}\n";
  return 0;
}
