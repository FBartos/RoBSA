// Sampling, bridge replay and exact fits use the same observed likelihood.
#include <algorithm>
#include <distribution/VectorDist.h>
#include <function/VectorFunction.h>
#include <module/Module.h>
#include <version.h>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>
#include <JRmath.h>

static_assert(JAGS_MAJOR >= 5, "RoBSA requires JAGS 5");
namespace {
constexpr double inf = std::numeric_limits<double>::infinity();
using Params = std::vector<const double*>;
using Lengths = std::vector<unsigned long>;
enum Family { Exponential=1, Weibull, LogNormal, LogLogistic, Gamma };
enum Observation { Right=0, Event, Left, Interval, Grouped };

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' An event or a one-sided censoring limit
//'
//' Evaluates the individual terms of `aft_score()`.
//'
//' @section Model and estimand of the contribution at one time:
//' Given log scale `eta` \eqn{\eta} and auxiliary `aux` \eqn{a}, write
//' \eqn{T=e^\eta U}. Under independent censoring, return log density
//' at an event, log CDF at a left censor and log survival at a right
//' censor. The five unit-scale laws of \eqn{U} are those of `.score()`.
//'
//' @section Derivation:
//' 1. For positive `time` \eqn{t}, put `lt` \eqn{=\log t} and
//'    `z` \eqn{=\log t-\eta}. Changing from log time to time subtracts
//'    `lt` from the log density because \eqn{dz/dt=1/t}.
//' 2. For Weibull, \eqn{U^a} is unit exponential. Thus `v` \eqn{=az},
//'    `h` \eqn{=e^v}, log survival is \eqn{-h} and log density is
//'    \eqn{\log a+v-\log t-h}. Exponential fixes shape to one. The
//'    left probability is \eqn{1-e^{-h}}, asymptotic to \eqn{h} at zero.
//' 3. For log-normal and log-logistic lifetimes, use the normal law
//'    with SD \eqn{a} and logistic law with scale \eqn{1/a}, respectively,
//'    at `z`. Both are centered at zero. `lower` selects the lower tail.
//' 4. For Gamma, \eqn{U} has shape \eqn{a} and rate one. Substituting
//'    \eqn{u=e^z} gives log density \eqn{az-u-\log\Gamma(a)-\log t}.
//'    When `u` underflows the lower tail uses \eqn{u^a/\Gamma(a+1)}
//'    and log survival returns zero, a limitation for very small shapes.
//' 5. At zero, survival is one and the CDF is zero. The log-normal density
//'    vanishes. The other densities vary as \eqn{t^{a-1}}, with limit
//'    \eqn{e^{-\eta}} at shape one.
//'
//' @section What must not change:
//' Keep the observed time units, family order and tail direction. Censoring
//' probabilities have no time Jacobian.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-maths.R` and `tests/testthat/test-cells.R`.
//' @noRd
double contribution(double time, double eta, double aux, int family, int observation) {
    if (time == 0) {
        if (observation == Right) return 0.;
        if (observation == Left || family == LogNormal) return -inf;
        if (family == Exponential || aux == 1) return -eta;
        return aux < 1 ? inf : -inf;
    }
    const double lt = std::log(time);
    const double z = lt - eta;
    const bool lower = observation == Left;
    const bool density = observation == Event;
    switch (family) {
    case Exponential:
    case Weibull: {
        const double shape = family == Exponential ? 1. : aux;
        const double v = shape*z;
        const double h = std::exp(v);
        if (density) return std::log(shape) + v - lt - h;
        if (!lower) return -h;
        return h == 0 ? v : std::log(-std::expm1(-h));
    }
    case LogNormal:
        if (density) return dnorm(z, 0., aux, true) - lt;
        return pnorm(z, 0., aux, lower, true);
    case LogLogistic:
        if (density) return dlogis(z, 0., 1./aux, true) - lt;
        return plogis(z, 0., 1./aux, lower, true);
    case Gamma:
        if (density) return aux*z - std::exp(z) - lgammafn(aux) - lt;
        if (std::exp(z) == 0.) return lower ? aux*z - lgammafn(aux+1.) : 0.;
        return pgamma(std::exp(z), aux, 1., lower, true);
    }
    throw std::domain_error("Unknown survival family.");
}

// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Log likelihood of one observed lifetime
//'
//' Handles the two endpoints of an interval for `aft_log()` and `Cells::logDensity()`.
//'
//' @section Model and estimand of the interval probability:
//' Conditional on the AFT predictor and auxiliary, a recorded interval
//' \eqn{(t,b]} contributes \eqn{\log P(t<T\le b)} under independent censoring.
//' Here `end` is \eqn{b} and `status` selects the observation type.
//'
//' @section Derivation:
//' 1. For a single endpoint return `contribution()` directly. For an interval
//'    subtract CDFs \eqn{F(b)-F(t)} if `cdf` \eqn{=\log F(b)\le-\log 2}.
//'    Otherwise use survivals \eqn{S(t)-S(b)} to avoid subtracting two
//'    probabilities near one in the upper tail.
//' 2. With `a` and `b` the log probabilities in subtraction order, factor
//'    out \eqn{e^a}. The log difference is \eqn{a+\log[-\mathrm{expm1}(b-a)]}.
//'    Zero leading mass gives log zero. Finite indistinguishable bounds
//'    cannot give a resolved probability.
//'
//' @section What must not change:
//' Pair the original endpoints and reverse the subtraction for survival.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-cells.R` and `tests/testthat/test-maths.R`.
//' @noRd
double aft_score(double t, double eta, double aux, int family, int status, double end) {
    if (status != Interval) return contribution(t,eta,aux,family,status);
    // Difference on the smaller tail for intervals near either endpoint.
    const double cdf = contribution(end,eta,aux,family,Left);
    const bool lower = cdf <= -std::log(2.);
    const double a = lower ? cdf : contribution(t,eta,aux,family,Right);
    const double b = lower ? contribution(t,eta,aux,family,Left) :
                             contribution(end,eta,aux,family,Right);
    if (a == -inf) return -inf;
    if (!(b < a)) throw std::domain_error("Survival interval probability cannot be resolved.");
    return a + std::log(-std::expm1(b-a));
}

// One deterministic JAGS node per Weibull component. Only shape changes
// invalidate the within-cell power sums. Centering at the largest log time
// gives each occupied cell at least one summand of one.
class PowerSum final : public jags::VectorFunction {
public:
    PowerSum() : VectorFunction("robsapower",4) {}
    bool checkParameterLength(const Lengths& len) const override {
        return len.size()==4 && len[0]==1 && len[1] && len[1]==len[2] && len[3];
    }
    unsigned long length(const Lengths& len, const Params&) const override { return len[3]; }
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Weibull power sums at a common shape
    //'
    //' Provides a deterministic parent of `Cells::logDensity()` for `.cell_likelihood()`.
    //'
    //' @section Model and estimand of the cached cumulative hazard:
    //' Conditional on shape `p[0]` \eqn{a>0}, a cell with common log scale
    //' \eqn{\eta} contributes a cumulative hazard
    //' \eqn{H=\sum_i(t_i e^{-\eta})^a} from positive events and right censors.
    //' Cache its part independent of the predictor.
    //'
    //' @section Derivation:
    //' 1. Let \eqn{h=\max_i\log t_i} in the cell. The shifts `p[1]` are
    //'    \eqn{u_i=\log t_i-h}. Factor the common term to obtain
    //'    \deqn{H=e^{a(h-\eta)}\sum_i e^{a u_i}.}
    //' 2. For the one-based group `id` in `p[2]` add each exponential to
    //'    `out[id-1]` and take its logarithm. Each group has a term equal to one.
    //'    `p[3]` sets the output length. Slots for ungrouped rows are unused.
    //' 3. A change of shape recomputes the sum. A change of predictor only
    //'    requires adding \eqn{a(h-\eta)} before exponentiating.
    //'
    //' @section What must not change:
    //' Count ties with their multiplicity. A right censor contributes hazard
    //' even when the cell has no events. Use group indices in the packed order.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `maths/checks/cells.py` and `tests/testthat/test-cells.R`.
    //' @noRd
    void evaluate(double* out, const Params& p, const Lengths& len) const override {
        std::fill(out,out+len[3],0.);
        for (size_t i=0; i<len[1]; ++i) {
            const double id = p[2][i];
            if (!(id>=1 && id<=len[3] && id==std::floor(id)))
                throw std::domain_error("Invalid Weibull cell index.");
            out[size_t(id)-1] += std::exp(*p[0] * p[1][i]);
        }
        for (size_t i=0; i<len[3]; ++i) if (out[i]>0.) out[i] = std::log(out[i]);
    }
};

class Cells final : public jags::VectorDist {
public:
    Cells() : VectorDist("drobsa_cells",10) {}
    bool checkParameterLength(const Lengths& len) const override {
        if (len.size()!=10 || !len[0] || len[1]!=1 || len[2]!=1 || !len[3]) return false;
        for (size_t j=4; j<9; ++j) if (len[j]!=len[3]) return false;
        return len[9]==1 || len[9]==len[3];
    }
    bool checkParameterValue(const Params& p, const Lengths& len) const override {
        const double family = *p[2];
        if (!std::isfinite(*p[1]) || *p[1]<=0. || !(family>=Exponential && family<=Gamma &&
            family==std::floor(family))) return false;
        for (size_t i=0; i<len[0]; ++i) if (!std::isfinite(p[0][i])) return false;
        for (size_t i=0; i<len[3]; ++i) {
            const double status=p[3][i], cell=p[5][i], count=p[6][i];
            if (!(status>=Right && status<=Grouped && status==std::floor(status)) ||
                !(cell>=1 && cell<=len[0] && cell==std::floor(cell)) ||
                !std::isfinite(count) || count<0 || count!=std::floor(count) ||
                !std::isfinite(p[4][i]) || p[4][i]<0 ||
                !std::isfinite(p[7][i]) || !std::isfinite(p[8][i])) return false;
            if (count==0 && (status!=Grouped || (family!=Exponential && family!=Weibull))) return false;
            if (status==Grouped && (family==LogLogistic || (family==Weibull && len[9]!=len[3]))) return false;
        }
        return true;
    }
    // MODEL AND ESTIMAND: ask the maintainer before changing them.
    // Record the decision in BayesToolsVerse (.agents/decisions/).
    //' Joint observed log likelihood by design cell
    //'
    //' Scores the data compiled by `.cell_likelihood()` in sampling and bridge replay.
    //'
    //' @section Model and estimand of the cell likelihood:
    //' Conditionally independent lifetimes have \eqn{T_i=e^{\eta_c}U_i}
    //' in cell \eqn{c}, with family and auxiliary `a` as in `contribution()`.
    //' Given noninformative censoring, sum log densities for events, log
    //' survivals for right censors, log CDFs for left censors and log interval
    //' probabilities for bounded observations. The sum includes all constants.
    //'
    //' @section Derivation:
    //' 1. `p[0]` holds the predictors indexed by `p[5]`. For ordinary rows
    //'    `obs` is 0 through 3. Multiply `aft_score()` at `x[i]` and `p[4][i]`
    //'    by the multiplicity `n`. Positive log-logistic events and right
    //'    censors use stored `lt` directly. With `u` \eqn{=a(\log t-\eta)}
    //'    and `q` \eqn{=\log(1+e^{-|u|})}, factor the larger term from
    //'    \eqn{1+e^u} to get \eqn{\log S=-\max(0,u)-q} and
    //'    \eqn{\log f=\log a-\log t-|u|-2q}.
    //' 2. On grouped rows `n` counts events. Let \eqn{E} contain their times
    //'    and \eqn{D} also include positive right censors for exponential and
    //'    Weibull. For exponential, sum \eqn{-t e^{-\eta}} over \eqn{D} and
    //'    add \eqn{-\eta} per event. With `moment` \eqn{=\log\sum_D t},
    //'    this is \eqn{-n\eta-\exp(\mathrm{moment}-\eta)}.
    //' 3. For Weibull, `lt` and `moment` hold \eqn{h=\max_D\log t}.
    //'    With `distance` in `p[4]` the event mean log time is
    //'    \eqn{m=h-\mathrm{distance}} when \eqn{n>0}. Each event adds
    //'    \eqn{\log a+a(\log t-\eta)-\log t} to the log survival.
    //'    `PowerSum::evaluate()` supplies `p[9][i]` \eqn{=P}. The sum is
    //'    \deqn{n[\log a+a(m-\eta)-m]-\exp[a(h-\eta)+P].}
    //'    With no events only the second term remains.
    //' 4. For log-normal events use the same anchored mean over \eqn{E}.
    //'    Since \eqn{\sum_E(\log t-m)=0}, the residual sum of squares is
    //'    `moment` \eqn{+n(m-\eta)^2}, where `moment` is the sum about \eqn{m}.
    //'    With `dev` \eqn{=(m-\eta)/a} the cell contributes
    //'    \deqn{n[-\log(a\sqrt{2\pi})-m-\mathrm{dev}^2/2]-\mathrm{moment}/(2a^2).}
    //' 5. For Gamma events `lt` stores \eqn{m} directly, `z` is \eqn{m-\eta}
    //'    and `moment` is \eqn{\log\sum_E t}. Summing the log densities gives
    //'    \deqn{n[az-m-\log\Gamma(a)]-\exp(\mathrm{moment}-\eta).}
    //'    All remaining censors use step 1.
    //'
    //' @section What must not change:
    //' Retain the event Jacobian and the shape constants. Subtract the predictor
    //' from the anchor before subtracting the event distance. The cell index
    //' and the index of the cached sum have different meanings.
    //'
    //' @section Decisions:
    //' None recorded
    //'
    //' @section Checks:
    //' `maths/checks/cells.py`, `tests/testthat/test-cells.R` and `tests/testthat/test-gamma-block.R`.
    //' @noRd
    double logDensity(const double* x, jags::PDFType, const Params& p, const Lengths& len) const override {
        const double a = *p[1];
        const int family = int(*p[2]);
        const double constant = family==Gamma ? lgammafn(a) :
            family==LogNormal ? dnorm(0.,0.,a,true) : std::log(a);
        double total=0.;
        for (size_t i=0; i<len[3]; ++i) {
            const int obs = int(p[3][i]);
            const double eta = p[0][size_t(p[5][i])-1];
            const double n = p[6][i], lt = p[7][i], moment = p[8][i];
            const double z = lt-eta;
            if (obs<=Event && family==LogLogistic && x[i]>0.) {
                const double u=a*z, q=std::log1p(std::exp(-std::abs(u)));
                total += n*(obs==Event ? constant-lt-std::abs(u)-2.*q : -std::max(0.,u)-q);
            } else if (obs<=Interval) {
                total += n*aft_score(x[i],eta,a,family,obs,p[4][i]);
            } else if (family==Exponential) {
                total += -n*eta - std::exp(moment-eta);
            } else if (family==Weibull) {
                const double distance = p[4][i];
                if (n>0.) total += n*(constant + a*(z-distance) - (lt-distance));
                total -= std::exp(a*(moment-eta) + p[9][i]);
            } else if (family==LogNormal) {
                const double distance = p[4][i];
                const double dev = (z-distance)/a;
                total += n*(constant-(lt-distance)-0.5*dev*dev) - 0.5*moment/a/a;
            } else if (family==Gamma) {
                total += n*(a*z-lt-constant) - std::exp(moment-eta);
            }
        }
        return total;
    }
    void randomSample(double*,const Params&,const Lengths&,jags::RNG*) const override {
        throw std::domain_error("A censored likelihood requires observed times and censoring codes.");
    }
    void support(double* l,double* u,const Params&,const Lengths& len) const override {
        std::fill(l,l+len[3],0.);
        std::fill(u,u+len[3],inf);
    }
    unsigned long length(const Lengths& len) const override { return len[3]; }
    bool isSupportFixed(const std::vector<bool>&) const override { return true; }
};

class AftModule final : public jags::Module {
public:
    AftModule() : Module("RoBSA") { insert(new Cells); insert(new PowerSum); }
    ~AftModule() override {
        for (auto* f : functions()) delete f;
        for (auto* p : distributions()) delete p;
    }
};
AftModule module;
} // namespace

#undef ISNAN
#undef R_FINITE
#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

namespace {
// MODEL AND ESTIMAND: ask the maintainer before changing them.
// Record the decision in BayesToolsVerse (.agents/decisions/).
//' Row scores in the original response order
//'
//' Exposes `aft_score()` to `.score()`.
//'
//' @section Model and estimand of the vector of observed scores:
//' Given a common family and row-specific predictors, auxiliaries and
//' observations, return the log likelihood contribution of each row as
//' defined by `.score()`. These are densities in time units or probabilities.
//'
//' @section Derivation:
//' 1. After R expands scalar inputs, align `t`, `eta`, `aux`, `status` and
//'    `end` by index. The integer `family` selects the common unit-scale law.
//' 2. Apply `aft_score()` to each tuple. The caller sums the result for
//'    independent observations in `.exact_component()`.
//'
//' @section What must not change:
//' Keep the row order and paired endpoints, including interval starts at zero.
//'
//' @section Decisions:
//' None recorded
//'
//' @section Checks:
//' `tests/testthat/test-event-targets.R` and `tests/testthat/test-maths.R`.
//' @noRd
SEXP aft_log(SEXP t, SEXP eta, SEXP aux, SEXP family, SEXP status, SEXP end) {
    const auto n = XLENGTH(t);
    if (TYPEOF(t)!=REALSXP || TYPEOF(eta)!=REALSXP || TYPEOF(aux)!=REALSXP ||
        TYPEOF(end)!=REALSXP || TYPEOF(family)!=INTSXP || TYPEOF(status)!=INTSXP ||
        XLENGTH(eta)!=n || XLENGTH(aux)!=n || XLENGTH(end)!=n || XLENGTH(status)!=n ||
        XLENGTH(family)!=1 || INTEGER(family)[0] < 1 || INTEGER(family)[0]>5)
        Rf_error("Invalid survival input lengths or types.");
    SEXP result = PROTECT(Rf_allocVector(REALSXP,n));
    char message[256] = {};
    try {
        for (R_xlen_t i=0; i<n; ++i) {
            const double lower = REAL(t)[i], upper = REAL(end)[i];
            const int observation = INTEGER(status)[i];
            if (observation < Right || observation > Interval)
                throw std::domain_error("Invalid survival observation code.");
            if (!std::isfinite(lower) || lower < 0. || !std::isfinite(upper) ||
                upper < 0. || (observation == Interval && upper <= lower))
                throw std::domain_error("Invalid survival times or interval bounds.");
            if (!std::isfinite(REAL(eta)[i]) || !std::isfinite(REAL(aux)[i]) || REAL(aux)[i] <= 0.)
                throw std::domain_error("Use finite predictors and positive finite auxiliary parameters.");
            REAL(result)[i] = aft_score(lower,REAL(eta)[i],REAL(aux)[i],
                                        INTEGER(family)[0],observation,upper);
        }
    } catch (const std::exception& e) {
        std::snprintf(message,sizeof(message),"%s",e.what());
    } catch (...) {
        std::snprintf(message,sizeof(message),"Unexpected survival likelihood error.");
    }
    UNPROTECT(1);
    if (message[0]) Rf_error("%s",message);
    return result;
}
const R_CallMethodDef methods[] = {
    {"aft_log", reinterpret_cast<DL_FUNC>(&aft_log), 6},
    {nullptr, nullptr, 0}
};
}

extern "C" void attribute_visible R_init_RoBSA(DllInfo* dll) {
    R_registerRoutines(dll,nullptr,methods,nullptr,nullptr);
    R_useDynamicSymbols(dll,FALSE);
    R_forceSymbols(dll,TRUE);
}
