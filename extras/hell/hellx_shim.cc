//////////////////////////////////////////////////////////////////////
// hellx_shim.cc -- minimal C shim between yadism (python, via ctypes)
// and the HELLx library (small-x resummed DIS coefficient functions,
// arXiv:1607.02153, arXiv:1708.07510).
//
// HELLx is NOT shipped with yadism: this file is compiled against the
// user's own HELLx installation (see build_shim.sh and README.md).
//
// Design:
//  * plain C interface with scalar arguments only, so that it can be
//    called through ctypes without any compiled python extension;
//  * one HELLxnf instance per nf is cached (the alpha_s tables are read
//    lazily by HELLx itself and kept in memory);
//  * HELLx terminates the process (exit/abort) on invalid input: an
//    unsupported matching order, alpha_s outside the tabulated range,
//    nf outside [3,6], missing tables.  Everything that can be checked
//    beforehand is checked here and reported through return codes /
//    NaN, so that the python side can raise a proper exception.
//////////////////////////////////////////////////////////////////////

#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "hell-x.hh"

namespace {

std::string g_datapath;
// use the LL' variant of the resummed anomalous dimension (tables in NLL-LLp)
bool g_llp = false;
std::map<int, HELLx::HELLxnf*> g_cache;
std::map<int, std::pair<double, double> > g_range;
// heavy-quark masses [GeV] covered by the massive tables (empty range if
// there are no massive tables for that nf)
std::map<int, std::pair<double, double> > g_mass_range;

// The massive tables are computed for a discrete set of physical charm and
// bottom masses, and HELLx silently extrapolates outside: a mass is accepted
// if it lies within the tabulated range, up to this tolerance factor.
const double kMassTolerance = 1.2;

const double kNaN = std::numeric_limits<double>::quiet_NaN();

// identifiers of the available functions (keep in sync with yadism/hell.py)
enum Id {
  C2G = 0,     // massless F2, gluon (contains a factor nf)
  CLG = 1,     // massless FL, gluon (contains a factor nf)
  KHG = 2,     // heavy-quark matching function K_hg
  MC2G = 3,    // massive NC F2, gluon
  MCLG = 4,    // massive NC FL, gluon
  MC2AXG = 5,  // massive NC F2, extra axial contribution, gluon
  MCLAXG = 6,  // massive NC FL, extra axial contribution, gluon
  MC2CCG = 7,  // massive CC F2, gluon
  MCLCCG = 8,  // massive CC FL, gluon
  MC3CCG = 9   // massive CC F3, gluon
};

bool is_massless(int id) { return id == C2G || id == CLG; }

// file-name tag of alpha_s, as in HELLx
std::string sas(double as) {
  std::ostringstream os;
  if (as < 0.01) os << "000" << int(1000 * as);
  else if (as < 0.1) os << "00" << int(1000 * as);
  else if (as < 1.) os << "0" << int(1000 * as);
  else os << int(1000 * as);
  return os.str();
}

// Read the heavy-quark masses of the massive tables for nf flavours from
// the table at the alpha_s value `as`.  The layout of a table is
//   version Np1 Np2 x_min x_mid x_max Nmass Q
// followed, for each mass, by m/Q and 8 columns of Np1+Np2 entries.
std::pair<double, double> read_mass_range(int nf, double as) {
  std::ostringstream name;
  name << g_datapath << (g_llp ? "/NLL-LLp" : "/NLL") << "/xtableCm_NLL_nf" << nf
       << "_alphas" << sas(as) << ".table";
  std::ifstream f(name.str().c_str());
  std::string vers;
  int np1, np2, nmass;
  double xmin, xmid, xmax, Q, mQ, tmp;
  double lo = 1., hi = 0.;
  if (!(f >> vers >> np1 >> np2 >> xmin >> xmid >> xmax >> nmass >> Q))
    return std::make_pair(lo, hi);
  for (int m = 0; m < nmass; m++) {
    if (!(f >> mQ)) return std::make_pair(1., 0.);
    for (int i = 0; i < 8 * (np1 + np2); i++) f >> tmp;
    if (m == 0 || mQ * Q < lo) lo = mQ * Q;
    if (m == 0 || mQ * Q > hi) hi = mQ * Q;
  }
  return std::make_pair(lo, hi);
}

// Return the cached HELLxnf object for nf flavours (NULL if it cannot
// be constructed without HELLx killing the process).
HELLx::HELLxnf* get(int nf) {
  if (nf < 3 || nf > 6 || g_datapath.empty()) return NULL;
  std::map<int, HELLx::HELLxnf*>::iterator it = g_cache.find(nf);
  if (it != g_cache.end()) return it->second;
  // HELLx exits if the info file is missing: check it first
  std::ostringstream info;
  info << g_datapath << "/NLL_nf" << nf << ".info";
  std::ifstream f(info.str().c_str());
  if (!f.good()) return NULL;
  f.close();
  HELLx::HELLxnf* p = new HELLx::HELLxnf(nf, HELLx::NLL, g_datapath);
  p->SetQuietMode(true);
  p->SetLLpMode(g_llp);
  std::vector<double> as;
  p->GetAvailableAlphas(as);
  g_range[nf] = std::make_pair(as.front(), as.back());
  g_mass_range[nf] = read_mass_range(nf, as.front());
  g_cache[nf] = p;
  return p;
}

}  // namespace

extern "C" {

// Store the directory of the HELLx data tables and select the variant of
// the resummation: llp = 0 is the HELLx default, llp = 1 uses the LL'
// anomalous dimension (the approach of arXiv:1708.07510), which is the
// variation used to estimate the uncertainty of the resummation.
// Any table loaded so far is dropped.  Returns 0 on success, 1 if no NLL
// info file can be found there.
int hellx_shim_load(const char* datapath, int llp) {
  for (std::map<int, HELLx::HELLxnf*>::iterator it = g_cache.begin(); it != g_cache.end(); ++it)
    delete it->second;
  g_cache.clear();
  g_range.clear();
  g_mass_range.clear();
  g_llp = (llp != 0);
  g_datapath = datapath ? datapath : "";
  if (g_datapath.empty()) return 1;
  for (int nf = 3; nf <= 6; nf++) {
    std::ostringstream info;
    info << g_datapath << "/NLL_nf" << nf << ".info";
    std::ifstream f(info.str().c_str());
    if (f.good()) return 0;
  }
  return 1;
}

// Tabulated alpha_s range for nf flavours.  Returns 0 on success.
int hellx_shim_alphas_range(int nf, double* as_min, double* as_max) {
  if (!get(nf)) return 1;
  *as_min = g_range[nf].first;
  *as_max = g_range[nf].second;
  return 0;
}

// Heavy-quark masses [GeV] covered by the massive tables for nf flavours.
// Returns 0 on success, 1 if there are no massive tables.
int hellx_shim_mass_range(int nf, double* m_min, double* m_max) {
  if (!get(nf)) return 1;
  if (g_mass_range[nf].first > g_mass_range[nf].second) return 1;
  *m_min = g_mass_range[nf].first;
  *m_max = g_mass_range[nf].second;
  return 0;
}

// Check whether the massive functions can be evaluated for the heavy quark
// with m/Q = mQ.  HELLx identifies the hard scale with its own internal
// Q(alpha_s) (a fixed two-loop running), so the mass it actually looks up
// in the tables is mQ * Q(alpha_s).  Return codes: 0 ok, 1 no massive
// tables for nf, 2 alpha_s out of range, 5 mass not covered by the tables
// (checked before the alpha_s range, so that it can be used to decide
// whether a heavy quark is available at all).
int hellx_shim_check_mass(int nf, double as, double mQ) {
  if (!get(nf)) return 1;
  if (g_mass_range[nf].first > g_mass_range[nf].second) return 1;
  const double m = mQ * HELLx::Qofalphas(as, nf);
  if (!(m >= g_mass_range[nf].first / kMassTolerance &&
        m <= g_mass_range[nf].second * kMassTolerance))
    return 5;
  if (!(as >= g_range[nf].first && as <= g_range[nf].second)) return 2;
  return 0;
}

// Check whether (id, nf, fo, as) can be evaluated.  Return codes:
//  0 ok, 1 tables for nf not available, 2 alpha_s out of range,
//  3 unsupported matching order, 4 unknown id.
// fo is the fixed order the resummation is matched to: 1 = NLO,
// 2 = NNLO, 3 = N3LO (massless coefficient functions only).
int hellx_shim_check(int id, int nf, int fo, double as) {
  if (id < C2G || id > MC3CCG) return 4;
  if (!get(nf)) return 1;
  if (!(as >= g_range[nf].first && as <= g_range[nf].second)) return 2;
  if (fo < 1 || fo > (is_massless(id) ? 3 : 2)) return 3;
  return 0;
}

// Evaluate the resummed contribution `id` (resummed minus its expansion
// up to the fixed order fo) at momentum fraction x.
//  * as is the PHYSICAL alpha_s(Q) in the nf-flavour scheme;
//  * mQ = m/Q is the heavy-quark mass over the hard scale (ignored by
//    the massless coefficient functions);
//  * the quark (pure-singlet) counterparts are CF/CA times the gluon.
// Returns NaN for any input HELLx would not survive, or would silently
// extrapolate (heavy-quark mass outside the tables).
double hellx_shim_eval(int id, int nf, int fo, double as, double x, double mQ) {
  if (hellx_shim_check(id, nf, fo, as) != 0) return kNaN;
  if (!(x > 0. && x <= 1.)) return kNaN;
  if (!is_massless(id) && hellx_shim_check_mass(nf, as, mQ) != 0) return kNaN;
  HELLx::HELLxnf* h = g_cache[nf];
  const HELLx::Order o = static_cast<HELLx::Order>(fo);
  switch (id) {
    case C2G: return h->deltaC2g(as, x, o);
    case CLG: return h->deltaCLg(as, x, o);
    case KHG: return h->deltaKhg(as, x, mQ, o);
    case MC2G: return h->deltaMC2g(as, x, mQ, o);
    case MCLG: return h->deltaMCLg(as, x, mQ, o);
    case MC2AXG: return h->deltaMC2axg(as, x, mQ, o);
    case MCLAXG: return h->deltaMCLaxg(as, x, mQ, o);
    case MC2CCG: return h->deltaMC2CCg(as, x, mQ, o);
    case MCLCCG: return h->deltaMCLCCg(as, x, mQ, o);
    case MC3CCG: return h->deltaMC3CCg(as, x, mQ, o);
  }
  return kNaN;
}

}  // extern "C"
