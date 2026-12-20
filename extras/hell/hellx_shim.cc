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
//    nf outside [3,6], missing or incompatible tables (in the latter
//    cases even with exit status 0).  Everything is checked here
//    beforehand and reported through return codes / NaN, so that the
//    python side can raise a proper exception.  In particular HELLx
//    reads the tables lazily, four alpha_s nodes at a time: before any
//    evaluation the shim verifies that the files HELLx is going to open
//    exist and carry the version of the code.
//////////////////////////////////////////////////////////////////////

#include <climits>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "hell-x.hh"
#include "version.hh"

namespace {

std::string g_datapath;
// use the LL' variant of the resummed anomalous dimension (tables in NLL-LLp)
bool g_llp = false;
std::map<int, HELLx::HELLxnf*> g_cache;
std::map<int, std::pair<double, double> > g_range;
// alpha_s nodes of the tables, read from the info file
std::map<int, std::vector<double> > g_alphas;
// tables which have been verified: (nf, massive?, index of the alpha_s node)
std::set<std::pair<std::pair<int, bool>, int> > g_checked;
// description of the last failure
std::string g_error;
// smallest x of the tables: below, HELLx freezes the tabulated part
std::map<int, double> g_xmin;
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

std::string variant_dir() { return g_llp ? "/NLL-LLp" : "/NLL"; }

std::string info_name(int nf) {
  std::ostringstream name;
  name << g_datapath << "/NLL_nf" << nf << ".info";
  return name.str();
}

// name of the table HELLx reads for nf flavours at the alpha_s value `as`
std::string table_name(int nf, bool massive, double as) {
  std::ostringstream name;
  name << g_datapath << variant_dir() << (massive ? "/xtableCm" : "/xtableC") << "_NLL_nf"
       << nf << "_alphas" << sas(as) << ".table";
  return name.str();
}

// Read the alpha_s nodes from the info file.  HELLx needs four nodes for
// its cubic interpolation and assumes them to be sorted: anything else
// is rejected (HELLx itself would read out of bounds).
bool read_alphas(int nf, std::vector<double>& as) {
  as.clear();
  const std::string name = info_name(nf);
  std::ifstream f(name.c_str());
  if (!f.good()) {
    g_error = "can not read " + name;
    return false;
  }
  double a;
  while (f >> a) as.push_back(a);
  bool ok = f.eof() && as.size() >= 4;
  for (size_t i = 0; ok && i < as.size(); i++)
    ok = as[i] > 0. && as[i] < 10. && (i == 0 || as[i] > as[i - 1]);
  if (!ok) {
    g_error = "invalid alpha_s grid in " + name;
    as.clear();
  }
  return ok;
}

// Does the table exist, with the version and the complete content HELLx
// expects?  HELLx does not check the extraction of the values: a truncated
// table would silently give finite, wrong results.  The whole file is
// parsed here, with the layout
//   version Np1 Np2 x_min x_mid x_max
// followed for the massless tables (xtableC) by 2 values for each of the
// Np1+Np2 points, and for the massive ones (xtableCm) by
//   Nmass Q
// and, for each mass, m/Q and 8 values for each point.  All values have to
// be finite and the ratios m/Q increasing.  If given, the smallest x and
// the range of the masses m = m/Q * Q [GeV] are returned.
bool table_ok(const std::string& name, bool massive, double* x_min = NULL,
              std::pair<double, double>* masses = NULL) {
  std::ifstream f(name.c_str());
  if (!f.good()) {
    g_error = "can not read the table " + name;
    return false;
  }
  std::string vers;
  int np1, np2;
  double xmin, xmid, xmax;
  if (!(f >> vers) || vers != VERSIONx) {
    g_error = "the table " + name + " has version '" + vers + "' instead of '" + VERSIONx + "'";
    return false;
  }
  const std::string corrupted = "the table " + name + " is corrupted or truncated";
  if (!(f >> np1 >> np2 >> xmin >> xmid >> xmax) || np1 < 2 || np2 < 1 || np1 > 100000 ||
      np2 > 100000 || !(xmin > 0. && xmin < xmid && xmid < xmax)) {
    g_error = corrupted;
    return false;
  }
  const int np = np1 + np2;
  double v;
  double lo = 1., hi = 0.;
  if (!massive) {
    for (int i = 0; i < 2 * np; i++)
      if (!(f >> v) || !std::isfinite(v)) {
        g_error = corrupted;
        return false;
      }
  } else {
    int nmass;
    double Q, mQ, last = 0.;
    if (!(f >> nmass >> Q) || nmass < 2 || nmass > 1000 || !(Q > 0.) || !std::isfinite(Q)) {
      g_error = corrupted;
      return false;
    }
    for (int m = 0; m < nmass; m++) {
      if (!(f >> mQ) || !std::isfinite(mQ) || !(mQ > last)) {
        g_error = corrupted;
        return false;
      }
      last = mQ;
      for (int i = 0; i < 8 * np; i++)
        if (!(f >> v) || !std::isfinite(v)) {
          g_error = corrupted;
          return false;
        }
      if (m == 0) lo = mQ * Q;
      hi = mQ * Q;
    }
  }
  // nothing but white space may follow
  std::string rest;
  if (f >> rest) {
    g_error = corrupted;
    return false;
  }
  if (x_min) *x_min = xmin;
  if (masses) *masses = std::make_pair(lo, hi);
  return true;
}

// Index of the alpha_s interval, exactly as in HELLxnf::alphas_interpolation:
// HELLx then reads the tables of the nodes k-1, ..., k+2.
int alphas_index(const std::vector<double>& vas, double as) {
  int k = 0;
  for (size_t i = 1; i < vas.size(); i++) {
    if (as < vas[i]) break;
    k++;
  }
  const int n = vas.size();
  if (k == 0) k++;
  if (k == n - 1) k -= 2;
  if (k == n - 2) k -= 1;
  return k;
}

// Verify the four tables HELLx reads to evaluate at `as` (which has to be
// inside the range).  Successful checks are cached.
bool tables_ok(int nf, bool massive, double as) {
  const std::vector<double>& vas = g_alphas[nf];
  const int k = alphas_index(vas, as);
  for (int i = k - 1; i < k + 3; i++) {
    if (i < 0 || i >= int(vas.size())) {
      g_error = "invalid alpha_s grid in " + info_name(nf);
      return false;
    }
    const std::pair<std::pair<int, bool>, int> key(std::make_pair(nf, massive), i);
    if (g_checked.count(key)) continue;
    double xmin = 0.;
    if (!table_ok(table_name(nf, massive, vas[i]), massive, &xmin)) return false;
    // the smallest x comes from a table which is actually used
    if (!massive && !g_xmin.count(nf)) g_xmin[nf] = xmin;
    g_checked.insert(key);
  }
  return true;
}

// Heavy-quark masses [GeV] of the massive tables for nf flavours, read from
// the table at the alpha_s value `as` (empty range, lo > hi, if that table
// is missing or not complete).
std::pair<double, double> read_mass_range(int nf, double as) {
  std::pair<double, double> masses(1., 0.);
  const std::string keep = g_error;
  if (!table_ok(table_name(nf, true, as), true, NULL, &masses)) {
    masses = std::make_pair(1., 0.);
    g_error = keep;
  }
  return masses;
}

// Return the cached HELLxnf object for nf flavours (NULL if it cannot
// be constructed without HELLx killing the process).
HELLx::HELLxnf* get(int nf) {
  if (nf < 3 || nf > 6 || g_datapath.empty()) return NULL;
  std::map<int, HELLx::HELLxnf*>::iterator it = g_cache.find(nf);
  if (it != g_cache.end()) return it->second;
  // HELLx exits if the info file is missing, and trusts its content:
  // check it first
  std::vector<double> as;
  if (!read_alphas(nf, as)) return NULL;
  HELLx::HELLxnf* p = new HELLx::HELLxnf(nf, HELLx::NLL, g_datapath);
  p->SetQuietMode(true);
  p->SetLLpMode(g_llp);
  // HELLx has to see the very same grid
  std::vector<double> has;
  p->GetAvailableAlphas(has);
  if (has != as) {
    g_error = "invalid alpha_s grid in " + info_name(nf);
    delete p;
    return NULL;
  }
  g_alphas[nf] = as;
  g_range[nf] = std::make_pair(as.front(), as.back());
  double xmin = 0.;
  if (table_ok(table_name(nf, false, as.front()), false, &xmin)) g_xmin[nf] = xmin;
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
// On success any table loaded so far is dropped; on failure the previous
// configuration (if any) is left untouched.  Returns 0 on success, 1 if no
// usable set of NLL tables for the selected variant can be found there
// (see hellx_shim_last_error): for at least one nf the info file has to be
// valid, read by HELLx as it is, and the massless tables of four
// consecutive alpha_s nodes (what an interpolation needs) have to be usable.
int hellx_shim_load(const char* datapath, int llp) {
  // validate the candidate before touching the current state
  const std::string old_datapath = g_datapath;
  const bool old_llp = g_llp;
  g_llp = (llp != 0);
  g_datapath = datapath ? datapath : "";
  // HELLx opens the tables lazily: a relative path would be resolved
  // against the working directory of that moment
  if (!g_datapath.empty()) {
    char* resolved = realpath(g_datapath.c_str(), NULL);
    if (resolved) {
      g_datapath = resolved;
      free(resolved);
    }
  }
  bool ok = false;
  if (g_datapath.empty()) {
    g_error = "no data path given";
  } else {
    // report the most specific failure: a problem with the tables of a
    // flavour number whose info file is fine, else an info file which is
    // there but invalid, else the first missing info file
    std::string missing_error, info_error, table_error;
    for (int nf = 3; nf <= 6 && !ok; nf++) {
      std::vector<double> as;
      if (!read_alphas(nf, as)) {
        const bool exists = std::ifstream(info_name(nf).c_str()).good();
        std::string& slot = exists ? info_error : missing_error;
        if (slot.empty()) slot = g_error;
        continue;
      }
      // HELLx has to read the very same grid (it drops e.g. a last node
      // which is not followed by white space)
      {
        HELLx::HELLxnf probe(nf, HELLx::NLL, g_datapath);
        std::vector<double> has;
        probe.GetAvailableAlphas(has);
        if (has != as) {
          if (info_error.empty()) info_error = "invalid alpha_s grid in " + info_name(nf);
          continue;
        }
      }
      // the interpolation in alpha_s needs four consecutive nodes: look
      // for one such window of massless tables (the other ones are checked
      // when they are needed)
      const int n = as.size();
      std::vector<int> good(n, -1);
      std::string first_error;
      for (int k = 1; k + 2 < n && !ok; k++) {
        bool window = true;
        for (int i = k - 1; i < k + 3 && window; i++) {
          if (good[i] < 0) {
            good[i] = table_ok(table_name(nf, false, as[i]), false) ? 1 : 0;
            if (!good[i] && first_error.empty()) first_error = g_error;
          }
          window = good[i] == 1;
        }
        ok = window;
      }
      if (!ok && table_error.empty()) table_error = first_error;
    }
    if (!ok)
      g_error = !table_error.empty() ? table_error
                                     : (!info_error.empty() ? info_error : missing_error);
  }
  if (!ok) {
    // keep the previous configuration, with its tables
    g_datapath = old_datapath;
    g_llp = old_llp;
    return 1;
  }
  for (std::map<int, HELLx::HELLxnf*>::iterator it = g_cache.begin(); it != g_cache.end(); ++it)
    delete it->second;
  g_cache.clear();
  g_range.clear();
  g_mass_range.clear();
  g_alphas.clear();
  g_checked.clear();
  g_xmin.clear();
  g_error.clear();
  return 0;
}

// Description of the last failure of load or of a check (empty if none).
const char* hellx_shim_last_error() { return g_error.c_str(); }

// Version of the HELLx code the shim has been compiled against.
const char* hellx_shim_version() { return VERSIONx; }

// Smallest x of the tables for nf flavours: below it HELLx does not
// extrapolate, but freezes the tabulated part of the result at this value
// (without any message, since the shim runs HELLx in quiet mode).
// Returns 0 on success.
int hellx_shim_xmin(int nf, double* x_min) {
  if (!get(nf) || !g_xmin.count(nf)) return 1;
  *x_min = g_xmin[nf];
  return 0;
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
// whether a heavy quark is available at all), 6 a table needed at this
// alpha_s is missing or incompatible (see hellx_shim_last_error).
int hellx_shim_check_mass(int nf, double as, double mQ) {
  if (!get(nf)) return 1;
  if (g_mass_range[nf].first > g_mass_range[nf].second) {
    // say why: the table the masses are read from
    const std::string name = table_name(nf, true, g_range[nf].first);
    if (table_ok(name, true)) g_error = "no heavy-quark masses in the table " + name;
    return 1;
  }
  const double m = mQ * HELLx::Qofalphas(as, nf);
  if (!(m >= g_mass_range[nf].first / kMassTolerance &&
        m <= g_mass_range[nf].second * kMassTolerance))
    return 5;
  if (!(as >= g_range[nf].first && as <= g_range[nf].second)) return 2;
  if (!tables_ok(nf, true, as)) return 6;
  return 0;
}

// Check whether (id, nf, fo, as) can be evaluated.  Return codes:
//  0 ok, 1 tables for nf not available, 2 alpha_s out of range,
//  3 unsupported matching order, 4 unknown id, 6 a table needed at this
//  alpha_s is missing or incompatible (see hellx_shim_last_error).
// The massive functions fall back to the massless ones and to the matching
// function for small m/Q, so they need both sets of tables.
// fo is the fixed order the resummation is matched to: 1 = NLO,
// 2 = NNLO, 3 = N3LO (massless coefficient functions only).
int hellx_shim_check(int id, int nf, int fo, double as) {
  if (id < C2G || id > MC3CCG) return 4;
  if (!get(nf)) return 1;
  if (!(as >= g_range[nf].first && as <= g_range[nf].second)) return 2;
  if (fo < 1 || fo > (is_massless(id) ? 3 : 2)) return 3;
  if (!tables_ok(nf, false, as)) return 6;
  if (!is_massless(id) && !tables_ok(nf, true, as)) return 6;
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
