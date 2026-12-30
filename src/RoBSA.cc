// The same contribution is evaluated by JAGS, direct bridge replay and
// exact (all-point-prior) components. Parameters are on the AFT scale.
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
enum Observation { Right=0, Event, Left, Interval, Grouped, OffsetCell };

// log time removes products of very large times and tiny rates.
// d(log time)/dt = 1/t is required for the observed density.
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

class Aft final : public jags::VectorDist {
public:
    Aft() : VectorDist("drobsa_aft",5) {}
    bool checkParameterLength(const Lengths& len) const override {
        for (auto k : len) if (k != 1) return false;
        return len.size() == 5;
    }
    bool checkParameterValue(const Params& par, const Lengths&) const override {
        for (auto p : par) if (!std::isfinite(*p)) return false;
        const double family = *par[2], status = *par[3];
        return *par[1] > 0. && family >= Exponential && family <= Gamma &&
               family == std::floor(family) && status >= Right && status <= Interval &&
               status == std::floor(status) && *par[4] >= 0.;
    }
    double logDensity(const double* x, jags::PDFType, const Params& p, const Lengths&) const override {
        return aft_score(*x,*p[0],*p[1],int(*p[2]),int(*p[3]),*p[4]);
    }
    void randomSample(double*,const Params&,const Lengths&,jags::RNG*) const override {
        throw std::domain_error("A censored likelihood requires observed times and censoring codes.");
    }
    void support(double* l,double* u,const Params&,const Lengths&) const override {
        *l=0.;
        *u=inf;
    }
    unsigned long length(const Lengths&) const override { return 1; }
    bool isSupportFixed(const std::vector<bool>&) const override { return true; }
};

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

// A fully observed likelihood. Codes 0:3 retain the original time and
// interval endpoints. Codes 4 and 5 hold counts and cell statistics.
// The Weibull and lognormal mean log time is logTime - end. Code 5
// marks a positive offset. Earlier code 4 rows can also contain one.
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
            if (!(status>=Right && status<=OffsetCell && status==std::floor(status)) ||
                !(cell>=1 && cell<=len[0] && cell==std::floor(cell)) ||
                !std::isfinite(count) || count<0 || count!=std::floor(count) ||
                !std::isfinite(p[4][i]) || p[4][i]<0 ||
                !std::isfinite(p[7][i]) || !std::isfinite(p[8][i])) return false;
            if (count==0 && (status!=Grouped || (family!=Exponential && family!=Weibull))) return false;
            if (status==OffsetCell && (p[4][i]==0. || (family!=Weibull && family!=LogNormal))) return false;
            if (status>=Grouped && (family==LogLogistic || (family==Weibull && len[9]!=len[3]))) return false;
        }
        return true;
    }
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
    AftModule() : Module("RoBSA") { insert(new Aft); insert(new Cells); insert(new PowerSum); }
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
