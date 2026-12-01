// microsim_rcpp.cpp
// Implements two Rcpp/C++ microsimulation architectures for the History- & Time-Dependent
// Monthly Sick-Sicker Model:
//   4. run_rcpp_full()   : Full-history matrix storage O(n_i * n_t)
//   5. run_rcpp_stream() : Constant-memory streaming with Welford online stats + adaptive MCSE stopping O(1)
//
// Uses identical SplitMix64 deterministic per-individual RNG and Common Random Numbers (CRN)
// so Rcpp_full and Rcpp_stream produce identical results (< 1e-12 difference).

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>

using namespace Rcpp;

// Fast deterministic SplitMix64 PRNG (zero global RNG contention, identical across runs/threads)
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    inline uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    inline double next_unif() {
        // Uniform in (0, 1)
        return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }
    inline double next_normal() {
        double u1 = next_unif();
        double u2 = next_unif();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    }
};

struct ModelParamsCpp {
    int n_t;
    double dt;
    double d_c, d_e, wtp;
    double r_HD0, age_beta, r_HS1, r_S1H, r_S1S2, rr_S1, rr_S2, hr_Trt;
    double relapse_beta, dur_prog_beta, dur_rec_beta;
    double frailty_sd, age_mean, age_sd, age_min, age_max;
    double ses_mult[5];
    double c_H, c_S1, c_S1_relapse, c_S2, c_Trt;
    double u_H, u_S1, u_S2, u_Trt;
    double u_dur_pen_no_trt, u_dur_pen_trt, u_S1_min_no_trt, u_S1_min_trt;
};

static ModelParamsCpp extract_params(const List& p) {
    ModelParamsCpp mp;
    mp.n_t = as<int>(p["n.t"]);
    mp.dt  = as<double>(p["dt"]);
    mp.d_c = as<double>(p["d.c"]);
    mp.d_e = as<double>(p["d.e"]);
    mp.wtp = as<double>(p["wtp"]);

    mp.r_HD0    = as<double>(p["r.HD0"]);
    mp.age_beta = as<double>(p["age.beta"]);
    mp.r_HS1    = as<double>(p["r.HS1"]);
    mp.r_S1H    = as<double>(p["r.S1H"]);
    mp.r_S1S2   = as<double>(p["r.S1S2"]);
    mp.rr_S1    = as<double>(p["rr.S1"]);
    mp.rr_S2    = as<double>(p["rr.S2"]);
    mp.hr_Trt   = as<double>(p["hr.Trt"]);

    mp.relapse_beta  = as<double>(p["relapse.beta"]);
    mp.dur_prog_beta = as<double>(p["dur.prog.beta"]);
    mp.dur_rec_beta  = as<double>(p["dur.rec.beta"]);

    mp.frailty_sd = as<double>(p["frailty.sd"]);
    mp.age_mean   = as<double>(p["age.mean"]);
    mp.age_sd     = as<double>(p["age.sd"]);
    mp.age_min    = as<double>(p["age.min"]);
    mp.age_max    = as<double>(p["age.max"]);

    NumericVector sm = p["ses.mult"];
    for (int k = 0; k < 5; ++k) mp.ses_mult[k] = sm[k];

    mp.c_H          = as<double>(p["c.H"]);
    mp.c_S1         = as<double>(p["c.S1"]);
    mp.c_S1_relapse = as<double>(p["c.S1.relapse"]);
    mp.c_S2         = as<double>(p["c.S2"]);
    mp.c_Trt        = as<double>(p["c.Trt"]);

    mp.u_H              = as<double>(p["u.H"]);
    mp.u_S1             = as<double>(p["u.S1"]);
    mp.u_S2             = as<double>(p["u.S2"]);
    mp.u_Trt            = as<double>(p["u.Trt"]);
    mp.u_dur_pen_no_trt = as<double>(p["u.dur.pen.no_trt"]);
    mp.u_dur_pen_trt    = as<double>(p["u.dur.pen.trt"]);
    mp.u_S1_min_no_trt  = as<double>(p["u.S1.min.no_trt"]);
    mp.u_S1_min_trt     = as<double>(p["u.S1.min.trt"]);
    return mp;
}

inline void sample_transition_ind(int state, double age_t, double frailty, double ses_m,
                                  int dur_s1, int relapse, int trt, const ModelParamsCpp& mp,
                                  double u, int& next_s) {
    if (state == 4) {
        next_s = 4;
        return;
    }
    double r_HD = mp.r_HD0 * std::exp(mp.age_beta * (age_t - 50.0));
    if (state == 1) {
        double r_hs1 = mp.r_HS1 * frailty * ses_m * (1.0 + mp.relapse_beta * relapse);
        double r_tot = r_hs1 + r_HD;
        double p_exit = 1.0 - std::exp(-r_tot * mp.dt);
        double p1 = 1.0 - p_exit;
        double p2 = p1 + p_exit * (r_hs1 / r_tot);
        if (u <= p1) next_s = 1;
        else if (u <= p2) next_s = 2;
        else next_s = 4;
    } else if (state == 2) {
        double dur_yrs = dur_s1 * mp.dt;
        double r_s1h  = mp.r_S1H * std::exp(-mp.dur_rec_beta * dur_yrs);
        double hr     = (trt == 1) ? mp.hr_Trt : 1.0;
        double r_s1s2 = mp.r_S1S2 * frailty * (1.0 + mp.dur_prog_beta * dur_yrs) * hr;
        double r_s1d  = mp.rr_S1 * r_HD;
        double r_tot  = r_s1h + r_s1s2 + r_s1d;
        double p_exit = 1.0 - std::exp(-r_tot * mp.dt);
        double p1 = p_exit * (r_s1h / r_tot);
        double p2 = p1 + (1.0 - p_exit);
        double p3 = p2 + p_exit * (r_s1s2 / r_tot);
        if (u <= p1) next_s = 1;
        else if (u <= p2) next_s = 2;
        else if (u <= p3) next_s = 3;
        else next_s = 4;
    } else { // state == 3
        double r_s2d = mp.rr_S2 * r_HD;
        double p_s2d = 1.0 - std::exp(-r_s2d * mp.dt);
        next_s = (u <= (1.0 - p_s2d)) ? 3 : 4;
    }
}

inline double ind_cost(int state, int relapse, int trt, const ModelParamsCpp& mp) {
    if (state == 1) return mp.c_H * mp.dt;
    if (state == 2) return (mp.c_S1 + mp.c_S1_relapse * relapse + (trt ? mp.c_Trt : 0.0)) * mp.dt;
    if (state == 3) return (mp.c_S2 + (trt ? mp.c_Trt : 0.0)) * mp.dt;
    return 0.0;
}

inline double ind_util(int state, int dur_s1, int trt, const ModelParamsCpp& mp) {
    if (state == 1) return mp.u_H * mp.dt;
    if (state == 2) {
        double dur_yrs = dur_s1 * mp.dt;
        double u = trt ? std::max(mp.u_S1_min_trt, mp.u_Trt - mp.u_dur_pen_trt * dur_yrs)
                       : std::max(mp.u_S1_min_no_trt, mp.u_S1 - mp.u_dur_pen_no_trt * dur_yrs);
        return u * mp.dt;
    }
    if (state == 3) return mp.u_S2 * mp.dt;
    return 0.0;
}

struct WelfordStat {
    double n = 0.0;
    double mean = 0.0;
    double M2 = 0.0;
    inline void update(double x) {
        n += 1.0;
        double d1 = x - mean;
        mean += d1 / n;
        double d2 = x - mean;
        M2 += d1 * d2;
    }
    inline double mcse() const {
        if (n <= 1.0) return 0.0;
        return std::sqrt((M2 / (n - 1.0)) / n);
    }
};

// [[Rcpp::export]]
List run_rcpp_full(int n_i, List params, int seed = 1, bool keep_trace = true) {
    ModelParamsCpp mp = extract_params(params);
    int n_t = mp.n_t;
    int cols = n_t + 1;

    std::vector<double> dwc(cols), dwe(cols);
    for (int t = 0; t <= n_t; ++t) {
        dwc[t] = 1.0 / std::pow(1.0 + mp.d_c, t * mp.dt);
        dwe[t] = 1.0 / std::pow(1.0 + mp.d_e, t * mp.dt);
    }

    // Full trajectory matrices for both strategies:
    // states, costs, utilities, duration, relapses -> 2 strategies x n_i x (n_t+1)
    size_t mat_sz = static_cast<size_t>(n_i) * static_cast<size_t>(cols);
    std::vector<int>    m_M0(mat_sz), m_M1(mat_sz);
    std::vector<int>    m_dur0(mat_sz), m_dur1(mat_sz);
    std::vector<int>    m_rel0(mat_sz), m_rel1(mat_sz);
    std::vector<double> m_C0(mat_sz), m_C1(mat_sz);
    std::vector<double> m_E0(mat_sz), m_E1(mat_sz);

    std::vector<double> tc0(n_i), tc1(n_i), te0(n_i), te1(n_i);
    std::vector<int>    quintiles(n_i);

    for (int i = 0; i < n_i; ++i) {
        uint64_t ind_seed = static_cast<uint64_t>(seed) * 1000003ULL + static_cast<uint64_t>(i + 1) * 97ULL;
        SplitMix64 rng_cov(ind_seed);
        double age0 = std::min(std::max(mp.age_mean + mp.age_sd * rng_cov.next_normal(), mp.age_min), mp.age_max);
        double frailty = std::exp(mp.frailty_sd * rng_cov.next_normal());
        int q = std::min(4, static_cast<int>(std::floor(rng_cov.next_unif() * 5.0)));
        quintiles[i] = q;
        double ses_m = mp.ses_mult[q];

        size_t base = static_cast<size_t>(i) * static_cast<size_t>(cols);

        for (int trt = 0; trt <= 1; ++trt) {
            SplitMix64 rng_cyc(ind_seed ^ 0x517cc1b727220a95ULL);
            auto& M   = (trt == 0) ? m_M0   : m_M1;
            auto& dur = (trt == 0) ? m_dur0 : m_dur1;
            auto& rel = (trt == 0) ? m_rel0 : m_rel1;
            auto& C   = (trt == 0) ? m_C0   : m_C1;
            auto& E   = (trt == 0) ? m_E0   : m_E1;

            M[base]   = 1;
            dur[base] = 0;
            rel[base] = 0;
            C[base]   = ind_cost(1, 0, trt, mp);
            E[base]   = ind_util(1, 0, trt, mp);

            double sum_c = C[base] * dwc[0];
            double sum_e = E[base] * dwe[0];

            for (int t = 0; t < n_t; ++t) {
                size_t cur = base + t;
                size_t nxt = cur + 1;
                double age_t = age0 + t * mp.dt;
                double u = rng_cyc.next_unif();
                int next_s = 1;
                sample_transition_ind(M[cur], age_t, frailty, ses_m, dur[cur], rel[cur], trt, mp, u, next_s);

                int entered_s1 = (M[cur] != 2 && next_s == 2) ? 1 : 0;
                int stayed_s1  = (M[cur] == 2 && next_s == 2) ? 1 : 0;
                M[nxt]   = next_s;
                dur[nxt] = stayed_s1 ? (dur[cur] + 1) : (entered_s1 ? 1 : 0);
                rel[nxt] = rel[cur] + entered_s1;
                C[nxt]   = ind_cost(next_s, rel[nxt], trt, mp);
                E[nxt]   = ind_util(next_s, dur[nxt], trt, mp);

                sum_c += C[nxt] * dwc[t + 1];
                sum_e += E[nxt] * dwe[t + 1];
            }

            if (trt == 0) { tc0[i] = sum_c; te0[i] = sum_e; }
            else          { tc1[i] = sum_c; te1[i] = sum_e; }
        }
    }

    WelfordStat w_tc0, w_tc1, w_te0, w_te1, w_dC, w_dE, w_inmb;
    double sub_n[5] = {0}, sub_dC[5] = {0}, sub_dE[5] = {0};
    WelfordStat sub_inmb[5];

    for (int i = 0; i < n_i; ++i) {
        double dc = tc1[i] - tc0[i];
        double de = te1[i] - te0[i];
        double inmb = mp.wtp * de - dc;
        w_tc0.update(tc0[i]);
        w_tc1.update(tc1[i]);
        w_te0.update(te0[i]);
        w_te1.update(te1[i]);
        w_dC.update(dc);
        w_dE.update(de);
        w_inmb.update(inmb);

        int q = quintiles[i];
        sub_n[q] += 1.0;
        sub_dC[q] += dc;
        sub_dE[q] += de;
        sub_inmb[q].update(inmb);
    }

    NumericMatrix tr0(cols, 4), tr1(cols, 4);
    if (keep_trace) {
        for (int i = 0; i < n_i; ++i) {
            size_t base = static_cast<size_t>(i) * static_cast<size_t>(cols);
            for (int t = 0; t < cols; ++t) {
                tr0(t, m_M0[base + t] - 1) += 1.0;
                tr1(t, m_M1[base + t] - 1) += 1.0;
            }
        }
        for (int t = 0; t < cols; ++t) {
            for (int s = 0; s < 4; ++s) {
                tr0(t, s) /= static_cast<double>(n_i);
                tr1(t, s) /= static_cast<double>(n_i);
            }
        }
    }

    IntegerVector q_vec(5), n_vec(5);
    NumericVector q_dC(5), q_dE(5), q_inmb(5), q_mcse(5);
    for (int q = 0; q < 5; ++q) {
        q_vec[q] = q + 1;
        n_vec[q] = static_cast<int>(sub_n[q]);
        q_dC[q]  = sub_n[q] > 0 ? sub_dC[q] / sub_n[q] : 0.0;
        q_dE[q]  = sub_n[q] > 0 ? sub_dE[q] / sub_n[q] : 0.0;
        q_inmb[q] = sub_inmb[q].mean;
        q_mcse[q] = sub_inmb[q].mcse();
    }

    DataFrame sub_df = DataFrame::create(
        Named("quintile") = q_vec,
        Named("n") = n_vec,
        Named("mean_dC") = q_dC,
        Named("mean_dE") = q_dE,
        Named("mean_inmb") = q_inmb,
        Named("mcse_inmb") = q_mcse
    );

    return List::create(
        Named("n_sim") = n_i,
        Named("tc_no_trt") = w_tc0.mean, Named("mcse_tc_no_trt") = w_tc0.mcse(),
        Named("tc_trt")    = w_tc1.mean, Named("mcse_tc_trt")    = w_tc1.mcse(),
        Named("te_no_trt") = w_te0.mean, Named("mcse_te_no_trt") = w_te0.mcse(),
        Named("te_trt")    = w_te1.mean, Named("mcse_te_trt")    = w_te1.mcse(),
        Named("delta_C")   = w_dC.mean,  Named("mcse_delta_C")   = w_dC.mcse(),
        Named("delta_E")   = w_dE.mean,  Named("mcse_delta_E")   = w_dE.mcse(),
        Named("icer")      = w_dC.mean / w_dE.mean,
        Named("inmb")      = w_inmb.mean, Named("mcse_inmb")     = w_inmb.mcse(),
        Named("trace_no_trt") = keep_trace ? wrap(tr0) : R_NilValue,
        Named("trace_trt")    = keep_trace ? wrap(tr1) : R_NilValue,
        Named("subgroups")    = sub_df
    );
}

static inline void stream_one_individual(
    int i, int seed, int n_t, int cols, bool keep_trace,
    const ModelParamsCpp& mp,
    const std::vector<double>& dwc, const std::vector<double>& dwe,
    std::vector<double>& tr0_counts, std::vector<double>& tr1_counts,
    WelfordStat& w_tc0, WelfordStat& w_tc1, WelfordStat& w_te0, WelfordStat& w_te1,
    WelfordStat& w_dC, WelfordStat& w_dE, WelfordStat& w_inmb,
    double (&sub_n)[5], double (&sub_dC)[5], double (&sub_dE)[5],
    WelfordStat (&sub_inmb)[5]) {
    uint64_t ind_seed = static_cast<uint64_t>(seed) * 1000003ULL + static_cast<uint64_t>(i + 1) * 97ULL;
    SplitMix64 rng_cov(ind_seed);
    double age0 = std::min(std::max(mp.age_mean + mp.age_sd * rng_cov.next_normal(), mp.age_min), mp.age_max);
    double frailty = std::exp(mp.frailty_sd * rng_cov.next_normal());
    int q = std::min(4, static_cast<int>(std::floor(rng_cov.next_unif() * 5.0)));
    double ses_m = mp.ses_mult[q];

    double tc[2] = {0.0, 0.0};
    double te[2] = {0.0, 0.0};

    for (int trt = 0; trt <= 1; ++trt) {
        SplitMix64 rng_cyc(ind_seed ^ 0x517cc1b727220a95ULL);
        int state = 1;
        int dur = 0;
        int rel = 0;

        tc[trt] += ind_cost(state, rel, trt, mp) * dwc[0];
        te[trt] += ind_util(state, dur, trt, mp) * dwe[0];

        if (keep_trace) {
            if (trt == 0) tr0_counts[0] += 1.0;
            else          tr1_counts[0] += 1.0;
        }

        for (int t = 0; t < n_t; ++t) {
            double age_t = age0 + t * mp.dt;
            double u = rng_cyc.next_unif();
            int next_s = 1;
            sample_transition_ind(state, age_t, frailty, ses_m, dur, rel, trt, mp, u, next_s);

            int entered_s1 = (state != 2 && next_s == 2) ? 1 : 0;
            int stayed_s1  = (state == 2 && next_s == 2) ? 1 : 0;
            dur   = stayed_s1 ? (dur + 1) : (entered_s1 ? 1 : 0);
            rel  += entered_s1;
            state = next_s;

            tc[trt] += ind_cost(state, rel, trt, mp) * dwc[t + 1];
            te[trt] += ind_util(state, dur, trt, mp) * dwe[t + 1];

            if (keep_trace) {
                if (trt == 0) tr0_counts[(t + 1) * 4 + (state - 1)] += 1.0;
                else          tr1_counts[(t + 1) * 4 + (state - 1)] += 1.0;
            }
        }
    }

    double dc = tc[1] - tc[0];
    double de = te[1] - te[0];
    double inmb = mp.wtp * de - dc;

    w_tc0.update(tc[0]);
    w_tc1.update(tc[1]);
    w_te0.update(te[0]);
    w_te1.update(te[1]);
    w_dC.update(dc);
    w_dE.update(de);
    w_inmb.update(inmb);

    sub_n[q] += 1.0;
    sub_dC[q] += dc;
    sub_dE[q] += de;
    sub_inmb[q].update(inmb);
}

static List build_stream_list(
    int simulated, int cols, bool keep_trace,
    const std::vector<double>& tr0_counts, const std::vector<double>& tr1_counts,
    const WelfordStat& w_tc0, const WelfordStat& w_tc1,
    const WelfordStat& w_te0, const WelfordStat& w_te1,
    const WelfordStat& w_dC, const WelfordStat& w_dE, const WelfordStat& w_inmb,
    const double (&sub_n)[5], const double (&sub_dC)[5], const double (&sub_dE)[5],
    const WelfordStat (&sub_inmb)[5]) {
    NumericMatrix tr0, tr1;
    if (keep_trace) {
        tr0 = NumericMatrix(cols, 4);
        tr1 = NumericMatrix(cols, 4);
        for (int t = 0; t < cols; ++t) {
            for (int s = 0; s < 4; ++s) {
                tr0(t, s) = tr0_counts[t * 4 + s] / static_cast<double>(simulated);
                tr1(t, s) = tr1_counts[t * 4 + s] / static_cast<double>(simulated);
            }
        }
    }

    IntegerVector q_vec(5), n_vec(5);
    NumericVector q_dC(5), q_dE(5), q_inmb(5), q_mcse(5);
    for (int q = 0; q < 5; ++q) {
        q_vec[q] = q + 1;
        n_vec[q] = static_cast<int>(sub_n[q]);
        q_dC[q]  = sub_n[q] > 0 ? sub_dC[q] / sub_n[q] : 0.0;
        q_dE[q]  = sub_n[q] > 0 ? sub_dE[q] / sub_n[q] : 0.0;
        q_inmb[q] = sub_inmb[q].mean;
        q_mcse[q] = sub_inmb[q].mcse();
    }

    DataFrame sub_df = DataFrame::create(
        Named("quintile") = q_vec,
        Named("n") = n_vec,
        Named("mean_dC") = q_dC,
        Named("mean_dE") = q_dE,
        Named("mean_inmb") = q_inmb,
        Named("mcse_inmb") = q_mcse
    );

    return List::create(
        Named("n_sim") = simulated,
        Named("tc_no_trt") = w_tc0.mean, Named("mcse_tc_no_trt") = w_tc0.mcse(),
        Named("tc_trt")    = w_tc1.mean, Named("mcse_tc_trt")    = w_tc1.mcse(),
        Named("te_no_trt") = w_te0.mean, Named("mcse_te_no_trt") = w_te0.mcse(),
        Named("te_trt")    = w_te1.mean, Named("mcse_te_trt")    = w_te1.mcse(),
        Named("delta_C")   = w_dC.mean,  Named("mcse_delta_C")   = w_dC.mcse(),
        Named("delta_E")   = w_dE.mean,  Named("mcse_delta_E")   = w_dE.mcse(),
        Named("icer")      = w_dC.mean / w_dE.mean,
        Named("inmb")      = w_inmb.mean, Named("mcse_inmb")     = w_inmb.mcse(),
        Named("trace_no_trt") = keep_trace ? wrap(tr0) : R_NilValue,
        Named("trace_trt")    = keep_trace ? wrap(tr1) : R_NilValue,
        Named("subgroups")    = sub_df
    );
}

// [[Rcpp::export]]
List run_rcpp_stream(int n_i, List params, int seed = 1, bool keep_trace = true,
                     double mcse_tol = -1.0, int n_min = 2500, int check_every = 2500,
                     double z_boundary = -1.0, double mcse_tight = -1.0,
                     double mcse_guard = -1.0) {
    ModelParamsCpp mp = extract_params(params);
    int n_t = mp.n_t;
    int cols = n_t + 1;

    std::vector<double> dwc(cols), dwe(cols);
    for (int t = 0; t <= n_t; ++t) {
        dwc[t] = 1.0 / std::pow(1.0 + mp.d_c, t * mp.dt);
        dwe[t] = 1.0 / std::pow(1.0 + mp.d_e, t * mp.dt);
    }

    std::vector<double> tr0_counts(keep_trace ? cols * 4 : 0, 0.0);
    std::vector<double> tr1_counts(keep_trace ? cols * 4 : 0, 0.0);

    WelfordStat w_tc0, w_tc1, w_te0, w_te1, w_dC, w_dE, w_inmb;
    double sub_n[5] = {0}, sub_dC[5] = {0}, sub_dE[5] = {0};
    WelfordStat sub_inmb[5];

    int simulated = 0;
    for (int i = 0; i < n_i; ++i) {
        stream_one_individual(i, seed, n_t, cols, keep_trace, mp, dwc, dwe,
                              tr0_counts, tr1_counts, w_tc0, w_tc1, w_te0, w_te1,
                              w_dC, w_dE, w_inmb, sub_n, sub_dC, sub_dE, sub_inmb);
        simulated = i + 1;

        if (simulated >= n_min && (simulated % check_every == 0)) {
            double cur_mcse = w_inmb.mcse();
            bool stop = false;
            if (mcse_tol > 0.0 && cur_mcse <= mcse_tol) {
                stop = true;
            }
            if (!stop && z_boundary > 0.0 && mcse_tight > 0.0) {
                double eff_guard = (mcse_guard > 0.0) ? mcse_guard : (mcse_tight * 4.0);
                if ((std::abs(w_inmb.mean) > z_boundary * cur_mcse && cur_mcse <= eff_guard) ||
                    (cur_mcse <= mcse_tight)) {
                    stop = true;
                }
            }
            if (stop) break;
        }
    }

    return build_stream_list(simulated, cols, keep_trace, tr0_counts, tr1_counts,
                             w_tc0, w_tc1, w_te0, w_te1, w_dC, w_dE, w_inmb,
                             sub_n, sub_dC, sub_dE, sub_inmb);
}

// [[Rcpp::export]]
List run_rcpp_stein(int n_pilot, int n_max, double mcse_tol, List params, int seed = 1, bool keep_trace = false) {
    ModelParamsCpp mp = extract_params(params);
    int n_t = mp.n_t;
    int cols = n_t + 1;

    std::vector<double> dwc(cols), dwe(cols);
    for (int t = 0; t <= n_t; ++t) {
        dwc[t] = 1.0 / std::pow(1.0 + mp.d_c, t * mp.dt);
        dwe[t] = 1.0 / std::pow(1.0 + mp.d_e, t * mp.dt);
    }

    std::vector<double> tr0_counts(keep_trace ? cols * 4 : 0, 0.0);
    std::vector<double> tr1_counts(keep_trace ? cols * 4 : 0, 0.0);

    WelfordStat w_tc0, w_tc1, w_te0, w_te1, w_dC, w_dE, w_inmb;
    double sub_n[5] = {0}, sub_dC[5] = {0}, sub_dE[5] = {0};
    WelfordStat sub_inmb[5];

    int pilot = std::max(2, std::min(n_pilot, n_max));
    for (int i = 0; i < pilot; ++i) {
        stream_one_individual(i, seed, n_t, cols, keep_trace, mp, dwc, dwe,
                              tr0_counts, tr1_counts, w_tc0, w_tc1, w_te0, w_te1,
                              w_dC, w_dE, w_inmb, sub_n, sub_dC, sub_dE, sub_inmb);
    }

    double pilot_var = (w_inmb.n > 1.0) ? (w_inmb.M2 / (w_inmb.n - 1.0)) : 0.0;
    long long n_target = static_cast<long long>(std::ceil(pilot_var / (mcse_tol * mcse_tol)));
    int n_total = std::max(pilot, static_cast<int>(std::min<long long>(n_max, n_target)));

    for (int i = pilot; i < n_total; ++i) {
        stream_one_individual(i, seed, n_t, cols, keep_trace, mp, dwc, dwe,
                              tr0_counts, tr1_counts, w_tc0, w_tc1, w_te0, w_te1,
                              w_dC, w_dE, w_inmb, sub_n, sub_dC, sub_dE, sub_inmb);
    }

    return build_stream_list(n_total, cols, keep_trace, tr0_counts, tr1_counts,
                             w_tc0, w_tc1, w_te0, w_te1, w_dC, w_dE, w_inmb,
                             sub_n, sub_dC, sub_dE, sub_inmb);
}
