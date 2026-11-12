// gfind: self-training prokaryotic gene caller.
// Model: 3-periodic order-k Markov chain of coding sequence, scored as a
// log-odds against a homogeneous order-k background. Candidate genes are
// stop-to-stop open reading frames with the best-scoring start codon.
// Candidates are chosen greedily by score under overlap limits, and the
// model is retrained on the chosen genes for several rounds (GeneMark-S
// style self-training). The genetic code (which stop codons are active) is
// chosen by trying each candidate stop set and keeping the best-scoring one.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct Contig {
  std::string name;
  std::vector<uint8_t> s;   // codes 0..3 (A,C,G,T); 4 = other
  std::vector<uint8_t> rc;  // reverse complement of s
};

struct Cand {
  int ci;       // contig index
  int strand;   // 0 = +, 1 = -
  int L, R;     // forward 0-based inclusive coordinates, stop codon inside
  double score;
  bool partial; // start cut by the contig end
};

struct Model {
  int k = 0;
  int nctx = 1;
  std::vector<float> lp;  // [cp][ctx][x] log P(x | codon pos, ctx)
  std::vector<float> bg;  // [ctx][x]     log P(x | ctx), background
};

struct Params {
  int stopMask = 7;        // bit0 TAA, bit1 TAG, bit2 TGA are stops
  double minScore = 6.0;   // minimal candidate score kept (nats)
  double partialPen = -3.0;
  int maxOvSame = 60;      // max overlap with accepted genes on same strand
  int maxOvOpp = 60;       // max overlap with accepted genes on other strand
  int iters = 5;
  double minInitLen = 600; // initial training ORFs (bp)
  int forcedMode = -1;     // -1 = auto
  bool verbose = false;
};

const int kTAA = 48, kTAG = 50, kTGA = 56;

void setStops(int mask, bool isStop[64]) {
  for (int c = 0; c < 64; c++) isStop[c] = false;
  if (mask & 1) isStop[kTAA] = true;
  if (mask & 2) isStop[kTAG] = true;
  if (mask & 4) isStop[kTGA] = true;
}

// Start-codon log prior; -1e9 for codons that cannot start a gene.
double startW(int cod) {
  if (cod == 14) return 0.0;   // ATG
  if (cod == 46) return -1.2;  // GTG
  if (cod == 62) return -1.6;  // TTG
  return -1e9;
}

int pickOrder(double codingBases) {
  // Keep the number of model parameters well below the training data size.
  double x = codingBases / 400.0;
  int k = 2;
  while (k < 5 && x >= std::pow(4.0, k + 1)) k++;
  return k;
}

// Score candidates on one strand. `s` is the forward sequence when
// strand == 0, or the reverse complement when strand == 1.
void scanStrand(const std::vector<uint8_t>& s, int ci, int strand, const Model& M,
                const bool isStop[64], bool lengthMode, const Params& P,
                std::vector<Cand>& out, std::vector<double>& Q,
                std::vector<uint16_t>& ctxv) {
  const int n = static_cast<int>(s.size());
  if (n < 3) return;
  ctxv.assign(n, 0);
  const uint32_t mask = static_cast<uint32_t>(M.nctx - 1);
  uint32_t ctx = 0;
  for (int i = 0; i < n; i++) {
    ctxv[i] = static_cast<uint16_t>(ctx);
    int x = s[i] < 4 ? s[i] : 0;
    ctx = ((ctx << 2) | static_cast<uint32_t>(x)) & mask;
  }
  Q.assign(3 * (n + 1), 0.0);
  for (int r = 0; r < 3; r++) {
    double* q = &Q[static_cast<size_t>(r) * (n + 1)];
    double acc = 0.0;
    q[0] = 0.0;
    for (int i = 0; i < n; i++) {
      int cp = (i - r) % 3;
      if (cp < 0) cp += 3;
      double v = 0.0;
      int x = s[i];
      if (x < 4) {
        if (lengthMode) {
          v = 1.0;
        } else {
          int c = ctxv[i];
          v = M.lp[(static_cast<size_t>(cp) * M.nctx + c) * 4 + x] - M.bg[c * 4 + x];
        }
      }
      acc += v;
      q[i + 1] = acc;
    }
  }
  for (int r = 0; r < 3; r++) {
    const double* q = &Q[static_cast<size_t>(r) * (n + 1)];
    bool edge = true;  // segment still starts at the contig edge
    int segStart = r;
    double bestVal = -1e300;
    int bestA = -1;
    for (int p = r; p + 2 < n; p += 3) {
      int a0 = s[p], a1 = s[p + 1], a2 = s[p + 2];
      if (a0 > 3 || a1 > 3 || a2 > 3) {  // unknown base: hard break
        edge = false;
        segStart = p + 3;
        bestVal = -1e300;
        bestA = -1;
        continue;
      }
      int cod = a0 * 16 + a1 * 4 + a2;
      if (isStop[cod]) {
        int A = -1;
        double sc = 0.0;
        bool partial = false;
        if (bestA >= 0) {
          A = bestA;
          sc = q[p] + bestVal;
        } else if (edge) {
          A = segStart;
          sc = q[p] - q[segStart] + P.partialPen;
          partial = true;
        }
        if (A >= 0 && sc >= P.minScore) {
          Cand c;
          c.ci = ci;
          c.partial = partial;
          c.score = sc;
          if (strand == 0) {
            c.strand = 0;
            c.L = A;
            c.R = p + 2;
          } else {
            c.strand = 1;
            c.L = n - 1 - (p + 2);
            c.R = n - 1 - A;
          }
          out.push_back(c);
        }
        edge = false;
        segStart = p + 3;
        bestVal = -1e300;
        bestA = -1;
      } else {
        double w = startW(cod);
        if (w > -1e8) {
          double val = w - q[p];
          if (val > bestVal) {
            bestVal = val;
            bestA = p;
          }
        }
      }
    }
  }
}

// Greedy selection by score, with limits on overlap with accepted genes.
std::vector<Cand> selectGenes(std::vector<Cand> cands, const std::vector<Contig>& C,
                              const Params& P) {
  std::stable_sort(cands.begin(), cands.end(),
                   [](const Cand& a, const Cand& b) { return a.score > b.score; });
  std::vector<std::vector<uint8_t>> cov(2 * C.size());
  for (size_t i = 0; i < C.size(); i++) {
    cov[2 * i].assign(C[i].s.size(), 0);
    cov[2 * i + 1].assign(C[i].s.size(), 0);
  }
  std::vector<Cand> acc;
  for (const Cand& c : cands) {
    std::vector<uint8_t>& same = cov[2 * c.ci + c.strand];
    std::vector<uint8_t>& opp = cov[2 * c.ci + (1 - c.strand)];
    int os = 0, oo = 0;
    for (int i = c.L; i <= c.R; i++) {
      os += same[i];
      oo += opp[i];
    }
    if (os > P.maxOvSame || oo > P.maxOvOpp) continue;
    for (int i = c.L; i <= c.R; i++) same[i] = 1;
    acc.push_back(c);
  }
  return acc;
}

// Oriented coding sequence of a gene (start to last sense base).
void orient(const Contig& c, const Cand& g, std::vector<uint8_t>& o) {
  o.clear();
  if (g.strand == 0) {
    for (int i = g.L; i <= g.R - 3; i++) o.push_back(c.s[i]);
  } else {
    for (int i = g.R; i >= g.L + 3; i--) o.push_back(static_cast<uint8_t>(3 - c.s[i]));
  }
}

// Train on the genes and contigs of group `gid` (gid < 0: all of them).
Model trainModel(const std::vector<Contig>& C, const std::vector<Cand>& genes,
                 const std::vector<int>& grp, int gid, int k) {
  Model M;
  M.k = k;
  M.nctx = 1 << (2 * k);
  const uint32_t mask = static_cast<uint32_t>(M.nctx - 1);
  const double pseudo = 1.0;
  std::vector<double> cnt(static_cast<size_t>(3) * M.nctx * 4, pseudo);
  std::vector<double> bgc(static_cast<size_t>(M.nctx) * 4, pseudo);
  std::vector<uint8_t> o;
  for (const Cand& g : genes) {
    if (gid >= 0 && grp[g.ci] != gid) continue;
    orient(C[g.ci], g, o);
    uint32_t ctx = 0;
    for (size_t j = 0; j < o.size(); j++) {
      int x = o[j];
      if (j >= static_cast<size_t>(k)) {
        cnt[(static_cast<size_t>(j % 3) * M.nctx + ctx) * 4 + x] += 1.0;
      }
      ctx = ((ctx << 2) | static_cast<uint32_t>(x)) & mask;
    }
  }
  for (size_t ci = 0; ci < C.size(); ci++) {
    if (gid >= 0 && grp[ci] != gid) continue;
    for (const std::vector<uint8_t>* seq : {&C[ci].s, &C[ci].rc}) {
      uint32_t ctx = 0;
      int valid = 0;
      for (size_t i = 0; i < seq->size(); i++) {
        int x = (*seq)[i];
        if (x < 4) {
          if (valid >= k) bgc[static_cast<size_t>(ctx) * 4 + x] += 1.0;
          valid++;
          ctx = ((ctx << 2) | static_cast<uint32_t>(x)) & mask;
        } else {
          valid = 0;
          ctx = 0;
        }
      }
    }
  }
  M.lp.assign(static_cast<size_t>(3) * M.nctx * 4, 0.0f);
  for (int cp = 0; cp < 3; cp++) {
    for (int ctx = 0; ctx < M.nctx; ctx++) {
      size_t b = (static_cast<size_t>(cp) * M.nctx + ctx) * 4;
      double tot = 0;
      for (int x = 0; x < 4; x++) tot += cnt[b + x];
      for (int x = 0; x < 4; x++) M.lp[b + x] = static_cast<float>(std::log(cnt[b + x] / tot));
    }
  }
  M.bg.assign(static_cast<size_t>(M.nctx) * 4, 0.0f);
  for (int ctx = 0; ctx < M.nctx; ctx++) {
    size_t b = static_cast<size_t>(ctx) * 4;
    double tot = 0;
    for (int x = 0; x < 4; x++) tot += bgc[b + x];
    for (int x = 0; x < 4; x++) M.bg[b + x] = static_cast<float>(std::log(bgc[b + x] / tot));
  }
  return M;
}

std::vector<Cand> scanAll(const std::vector<Contig>& C, const std::vector<Model>& Ms,
                          const std::vector<int>& grp, const Params& P, bool lengthMode,
                          const bool isStop[64]) {
  std::vector<Cand> cands;
  std::vector<double> Q;
  std::vector<uint16_t> ctxv;
  for (size_t ci = 0; ci < C.size(); ci++) {
    const Model& M = Ms[grp[ci]];
    // Short contigs hold less evidence per gene, so they need a higher score.
    Params Pc = P;
    if (!lengthMode && C[ci].s.size() < 2500) Pc.minScore += 5.0;
    scanStrand(C[ci].s, static_cast<int>(ci), 0, M, isStop, lengthMode, Pc, cands, Q, ctxv);
    scanStrand(C[ci].rc, static_cast<int>(ci), 1, M, isStop, lengthMode, Pc, cands, Q, ctxv);
  }
  return cands;
}

struct RunResult {
  std::vector<Cand> genes;
  double totalScore = 0;
  double codingBases = 0;
};

// Contigs of large multi-contig inputs (metagenome-like or short-contig sets)
// may come from genomes of different GC. Split them into four groups by
// 1-D k-means on GC, and fit one model per group. Single genomes, and inputs
// under 2 Mb or with fewer than 50 contigs, stay in one group.
std::vector<int> groupContigs(const std::vector<Contig>& C, int& K) {
  std::vector<int> grp(C.size(), 0);
  K = 1;
  size_t total = 0;
  for (const Contig& c : C) total += c.s.size();
  size_t minTotal = 2000000;
  if (const char* v = std::getenv("GF_GROUPMIN")) minTotal = static_cast<size_t>(std::atof(v));
  if (total < minTotal || C.size() < 50) return grp;
  K = 4;
  std::vector<double> gc(C.size(), -1.0), w(C.size(), 0.0);
  for (size_t ci = 0; ci < C.size(); ci++) {
    size_t gcn = 0, acgt = 0;
    for (uint8_t x : C[ci].s) {
      if (x < 4) acgt++;
      if (x == 1 || x == 2) gcn++;
    }
    if (acgt > 0) {
      gc[ci] = static_cast<double>(gcn) / acgt;
      w[ci] = static_cast<double>(acgt);
    }
  }
  std::vector<double> sorted;
  for (size_t ci = 0; ci < C.size(); ci++)
    if (w[ci] > 0) sorted.push_back(gc[ci]);
  if (sorted.empty()) { K = 1; return grp; }
  std::sort(sorted.begin(), sorted.end());
  std::vector<double> centre(K);
  for (int g = 0; g < K; g++)
    centre[g] = sorted[(2 * g + 1) * sorted.size() / (2 * K)];
  for (int iter = 0; iter < 50; iter++) {
    std::vector<double> sum(K, 0.0), wsum(K, 0.0);
    for (size_t ci = 0; ci < C.size(); ci++) {
      if (w[ci] <= 0) continue;
      int best = 0;
      for (int g = 1; g < K; g++)
        if (std::fabs(gc[ci] - centre[g]) < std::fabs(gc[ci] - centre[best])) best = g;
      grp[ci] = best;
      sum[best] += w[ci] * gc[ci];
      wsum[best] += w[ci];
    }
    for (int g = 0; g < K; g++)
      if (wsum[g] > 0) centre[g] = sum[g] / wsum[g];
  }
  return grp;
}

// Train one model per group. A group with too little coding sequence falls
// back to the model of all contigs.
std::vector<Model> trainGroupModels(const std::vector<Contig>& C, const std::vector<Cand>& genes,
                                    const std::vector<int>& grp, int K) {
  std::vector<double> cb(K, 0.0);
  double cbAll = 0;
  for (const Cand& g : genes) {
    double len = static_cast<double>(g.R - g.L + 1);
    cb[grp[g.ci]] += len;
    cbAll += len;
  }
  std::vector<Model> Ms;
  if (K == 1) {
    Ms.push_back(trainModel(C, genes, grp, -1, pickOrder(cbAll)));
    return Ms;
  }
  Model global = trainModel(C, genes, grp, -1, pickOrder(cbAll));
  for (int g = 0; g < K; g++) {
    if (cb[g] < 30000.0)
      Ms.push_back(global);
    else
      Ms.push_back(trainModel(C, genes, grp, g, pickOrder(cb[g])));
  }
  return Ms;
}

RunResult runPipeline(const std::vector<Contig>& C, const Params& P, int stopMask,
                      const std::vector<int>& grp, int K) {
  bool isStop[64];
  setStops(stopMask, isStop);
  Params Pl = P;
  Pl.minScore = P.minInitLen;
  std::vector<Model> none(K);  // length-mode scanning does not use a model
  std::vector<Cand> init = scanAll(C, none, grp, Pl, true, isStop);
  std::vector<Cand> G = selectGenes(init, C, Pl);
  double cb0 = 0;
  for (const Cand& g : G) cb0 += static_cast<double>(g.R - g.L + 1);
  if (cb0 < 6000) {  // too little long ORF sequence to train on: accept shorter ORFs
    Pl.minScore = 120;
    init = scanAll(C, none, grp, Pl, true, isStop);
    G = selectGenes(init, C, Pl);
  }
  std::vector<Model> Ms = trainGroupModels(C, G, grp, K);
  double cb = 0;
  for (int it = 0; it < P.iters; it++) {
    std::vector<Cand> cands = scanAll(C, Ms, grp, P, false, isStop);
    G = selectGenes(cands, C, P);
    cb = 0;
    double tot = 0;
    for (const Cand& g : G) {
      cb += static_cast<double>(g.R - g.L + 1);
      tot += g.score;
    }
    if (P.verbose)
      std::fprintf(stderr, "  mask=%d iter=%d K=%d genes=%zu codingBp=%.0f sumScore=%.1f\n",
                   stopMask, it, K, G.size(), cb, tot);
    if (P.verbose && it + 1 == P.iters) {
      // Diagnostics for local analysis: all candidates, then accepted ones (flag 1).
      if (const char* dp = std::getenv("GF_DUMP")) {
        FILE* f = std::fopen(dp, "w");
        for (const Cand& c : cands)
          std::fprintf(f, "%d\t%d\t%d\t%d\t%.2f\t0\n", c.ci, c.strand, c.L, c.R, c.score);
        for (const Cand& c : G)
          std::fprintf(f, "%d\t%d\t%d\t%d\t%.2f\t1\n", c.ci, c.strand, c.L, c.R, c.score);
        std::fclose(f);
      }
    }
    if (it + 1 < P.iters) Ms = trainGroupModels(C, G, grp, K);
  }
  RunResult R;
  R.genes = G;
  R.codingBases = cb;
  for (const Cand& g : G) R.totalScore += g.score;
  return R;
}

bool readFasta(const char* path, std::vector<Contig>& out) {
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  while (std::getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (!line.empty() && line[0] == '>') {
      Contig c;
      size_t e = line.find_first_of(" \t", 1);
      c.name = line.substr(1, e == std::string::npos ? std::string::npos : e - 1);
      out.push_back(c);
    } else if (!out.empty()) {
      for (char ch : line) {
        int code;
        switch (ch) {
          case 'A': case 'a': code = 0; break;
          case 'C': case 'c': code = 1; break;
          case 'G': case 'g': code = 2; break;
          case 'T': case 't': code = 3; break;
          default: code = 4;
        }
        if (ch == ' ' || ch == '\t') continue;
        out.back().s.push_back(static_cast<uint8_t>(code));
      }
    }
  }
  for (Contig& c : out) {
    c.rc.resize(c.s.size());
    size_t n = c.s.size();
    for (size_t i = 0; i < n; i++) {
      int x = c.s[n - 1 - i];
      c.rc[i] = static_cast<uint8_t>(x < 4 ? 3 - x : 4);
    }
  }
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s genome.fna out.gff3 [threads]\n", argv[0]);
    return 2;
  }
  Params P;
  if (const char* v = std::getenv("GF_VERBOSE")) P.verbose = std::atoi(v) != 0;
  if (const char* v = std::getenv("GF_MODE")) P.forcedMode = std::atoi(v);
  if (const char* v = std::getenv("GF_MINSCORE")) P.minScore = std::atof(v);
  if (const char* v = std::getenv("GF_OVS")) P.maxOvSame = std::atoi(v);
  if (const char* v = std::getenv("GF_OVO")) P.maxOvOpp = std::atoi(v);

  std::vector<Contig> C;
  if (!readFasta(argv[1], C)) {
    std::fprintf(stderr, "cannot read %s\n", argv[1]);
    return 1;
  }

  int K = 1;
  std::vector<int> grp = groupContigs(C, K);
  if (P.verbose) std::fprintf(stderr, "contigs=%zu groups=%d\n", C.size(), K);

  // Genetic code: try the stop sets and keep the best one. TAA-only is
  // left out: it lets genes read through TAG and TGA and wins on noise.
  const int modes[3] = {7, 3, 5};  // {TAA,TAG,TGA}, {TAA,TAG} (code 4/25), {TAA,TGA}
  std::vector<Cand> best;
  int bestMask = 7;
  double bestScore = -1e300;
  for (int m : modes) {
    if (P.forcedMode >= 0 && m != P.forcedMode) continue;
    RunResult R = runPipeline(C, P, m, grp, K);
    if (P.verbose)
      std::fprintf(stderr, "mask=%d genes=%zu codingBp=%.0f totalScore=%.1f\n", m,
                   R.genes.size(), R.codingBases, R.totalScore);
    if (R.totalScore > bestScore) {
      bestScore = R.totalScore;
      bestMask = m;
      best = R.genes;
    }
  }
  if (P.verbose) std::fprintf(stderr, "chosen stop mask=%d\n", bestMask);

  std::ofstream out(argv[2]);
  if (!out) {
    std::fprintf(stderr, "cannot write %s\n", argv[2]);
    return 1;
  }
  out << "##gff-version 3\n";
  int id = 0;
  // Sort genes by contig then position for a tidy file.
  std::stable_sort(best.begin(), best.end(), [](const Cand& a, const Cand& b) {
    if (a.ci != b.ci) return a.ci < b.ci;
    return a.L < b.L;
  });
  for (const Cand& g : best) {
    id++;
    char buf[512];
    std::snprintf(buf, sizeof(buf), "%s\tgfind\tCDS\t%d\t%d\t%.2f\t%c\t0\tID=cds%d%s\n",
                  C[g.ci].name.c_str(), g.L + 1, g.R + 1, g.score,
                  g.strand == 0 ? '+' : '-', id, g.partial ? ";partial=true" : "");
    out << buf;
  }
  return 0;
}
