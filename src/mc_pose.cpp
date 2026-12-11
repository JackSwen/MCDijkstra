// mc_pose.cpp — two-stage Monte Carlo pose generator for a dimer.
//
// Input : a fixed monomer PDB and a moving monomer PDB (any two chains).
// Move  : the moving monomer's mass center is placed on a sphere around the
//         FIXED monomer's mass center:
//           - probing: starting at --dmin (default 10 A), --probe attempts
//             (default 100) are tried at each distance in 2-A steps; the
//             first distance with a clash-free attempt is d0 (too-close
//             distances never succeed, so they are skipped automatically)
//           - Monte Carlo: --attempt moving attempts at the FIRST distance
//             (d0); farther distances (2-A shells) get more attempts
//             following the SPHERE AREA RATIO: n(d) = N * (d/d0)^2
//           - each accepted position gets a fixed number of --rots random
//             rotations around its own center
// Clash : any fixed/moving atom pair closer than CLASH_MIN_DIST (compile-
//         time constant below) rejects the pose.
// Output: <outdir>/<CCCC>_<RRRR>_<DD>.pdb
//                    CCCC = mass-center cluster id (accepted position),
//                    RRRR = rotation attempt id,
//                    DD   = moving distance in A (integer)
//         pose_0000_0000.pdb             (the native, unmoved dimer)
//         <outdir>/moves.tsv             comprehensive log of EVERY attempt
//                                        (native, probing and Monte Carlo):
//           pose_id  phase  cluster_id  rot  dist  dirx diry dirz  tx ty tz
//           r00..r08  cx cy cz  status
//         <outdir>/levels.txt            per-distance acceptance statistics
//
// Usage:
//   mc_pose --fixed F.pdb --moving M.pdb --outdir DIR
//           [--attempt N] [--rots R] [--dmin D] [--dmax D]
//           [--probe P] [--seed S]

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// ----------------------------------------------------------------------
// compile-time parameters (change here, then recompile with "make")
// ----------------------------------------------------------------------
// minimal allowed distance (A) between any fixed-monomer atom and any
// moving-monomer atom; poses with a closer pair are rejected.
constexpr double CLASH_MIN_DIST = 4.0;

namespace {

struct Atom {
    std::string line;  // full PDB line
    double x = 0, y = 0, z = 0;
    double mass = 12.0;
};

struct Options {
    std::string fixedPdb, movingPdb, outdir;
    int attempt = 10000;      // moving attempts at the FIRST distance (d0)
    int rots = 1000;          // fixed rotations per accepted position
    int probe = 100;          // probing attempts per distance
    int threads = 1;          // OpenMP threads for the Monte Carlo phase
    double dmin = 10.0, dmax = 70.0;
    unsigned long long seed = 0;
};

void printUsage(const char* prog) {
    std::cout <<
        "Usage: " << prog << " --fixed F.pdb --moving M.pdb --outdir DIR [options]\n"
        "Options:\n"
        "  --fixed <pdb>   fixed monomer PDB\n"
        "  --moving <pdb>  moving monomer PDB\n"
        "  --outdir <dir>  output directory (pose PDBs, moves.tsv, levels.txt)\n"
        "  --attempt <n>   moving attempts at the first distance d0 (default 10000);\n"
        "                  distance d gets n*(d/d0)^2 attempts (sphere area ratio)\n"
        "  --rots <n>      fixed rotations per accepted position (default 1000)\n"
        "  --dmin <f>      probing start distance, A (default 10)\n"
        "  --dmax <f>      outer distance, A (default 70)\n"
        "  --probe <n>     attempts per distance while probing (default 100)\n"
        "  --threads <n>   OpenMP threads for the Monte Carlo phase (default 1)\n"
        "  --seed <n>      RNG seed (default: random)\n";
}

bool parseArgs(int argc, char** argv, Options& o) {
    auto next = [&](int& i, const char* name) -> const char* {
        if (i + 1 >= argc) {
            std::cerr << "ERROR: " << name << " needs a value\n";
            return nullptr;
        }
        return argv[++i];
    };
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        const char* v = nullptr;
        if (a == "--fixed") { v = next(i, a.c_str()); if (!v) return false; o.fixedPdb = v; }
        else if (a == "--moving") { v = next(i, a.c_str()); if (!v) return false; o.movingPdb = v; }
        else if (a == "--outdir") { v = next(i, a.c_str()); if (!v) return false; o.outdir = v; }
        else if (a == "--attempt") { v = next(i, a.c_str()); if (!v) return false; o.attempt = std::atoi(v); }
        else if (a == "--rots") { v = next(i, a.c_str()); if (!v) return false; o.rots = std::atoi(v); }
        else if (a == "--probe") { v = next(i, a.c_str()); if (!v) return false; o.probe = std::atoi(v); }
        else if (a == "--threads") { v = next(i, a.c_str()); if (!v) return false; o.threads = std::atoi(v); }
        else if (a == "--dmin") { v = next(i, a.c_str()); if (!v) return false; o.dmin = std::atof(v); }
        else if (a == "--dmax") { v = next(i, a.c_str()); if (!v) return false; o.dmax = std::atof(v); }
        else if (a == "--seed") { v = next(i, a.c_str()); if (!v) return false; o.seed = std::strtoull(v, nullptr, 10); }
        else if (a == "-h" || a == "--help") { printUsage(argv[0]); return false; }
        else { std::cerr << "ERROR: unknown option " << a << "\n"; return false; }
    }
    if (o.fixedPdb.empty() || o.movingPdb.empty() || o.outdir.empty()) {
        std::cerr << "ERROR: --fixed, --moving and --outdir are required\n";
        return false;
    }
    if (o.attempt < 1 || o.rots < 1 || o.probe < 1 || o.threads < 1 || o.dmax <= o.dmin || o.dmin < 0) {
        std::cerr << "ERROR: --attempt/--rots/--probe/--threads must be positive and --dmax > --dmin >= 0\n";
        return false;
    }
    return true;
}

std::string trim(const std::string& s) {
    std::size_t a = s.find_first_not_of(" \t");
    if (a == std::string::npos) return "";
    std::size_t b = s.find_last_not_of(" \t");
    return s.substr(a, b - a + 1);
}

// element -> atomic mass; unknown -> carbon (12), close enough for a center
double elementMass(const std::string& elem, const std::string& atomName) {
    if (elem == "H") return 1.008;
    if (elem == "C") return 12.011;
    if (elem == "N") return 14.007;
    if (elem == "O") return 15.999;
    if (elem == "P") return 30.974;
    if (elem == "S") return 32.065;
    if (!atomName.empty()) {
        switch (atomName[0]) {
            case 'H': return 1.008;
            case 'C': return 12.011;
            case 'N': return 14.007;
            case 'O': return 15.999;
            case 'P': return 30.974;
            case 'S': return 32.065;
        }
    }
    return 12.0;
}

bool readPdb(const std::string& path, std::vector<Atom>& atoms) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "ERROR: cannot open " << path << "\n";
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.size() < 54) continue;
        std::string rec = line.substr(0, 6);
        if (rec != "ATOM  " && rec != "HETATM") continue;
        Atom a;
        a.line = line;
        a.x = std::strtod(line.substr(30, 8).c_str(), nullptr);
        a.y = std::strtod(line.substr(38, 8).c_str(), nullptr);
        a.z = std::strtod(line.substr(46, 8).c_str(), nullptr);
        a.mass = elementMass(trim(line.substr(76, 2)), trim(line.substr(12, 4)));
        atoms.push_back(a);
    }
    if (atoms.empty()) {
        std::cerr << "ERROR: no atoms in " << path << "\n";
        return false;
    }
    return true;
}

void massCenter(const std::vector<Atom>& atoms, double& cx, double& cy, double& cz) {
    cx = cy = cz = 0.0;
    double m = 0.0;
    for (const Atom& a : atoms) {
        cx += a.mass * a.x;
        cy += a.mass * a.y;
        cz += a.mass * a.z;
        m += a.mass;
    }
    cx /= m;
    cy /= m;
    cz /= m;
}

// ----------------------------------------------------------------------
// clash check: uniform grid over the FIXED monomer (cell size = the clash
// distance, so any pair closer than it shares a cell or a neighbor cell)
// ----------------------------------------------------------------------
struct Grid {
    double cell = CLASH_MIN_DIST;
    double minx = 0, miny = 0, minz = 0;
    int nx = 0, ny = 0, nz = 0;
    std::vector<std::vector<int>> cells;

    void build(const std::vector<Atom>& atoms) {
        minx = miny = minz = 1e300;
        double maxx = -1e300, maxy = -1e300, maxz = -1e300;
        for (const Atom& a : atoms) {
            minx = std::min(minx, a.x);
            miny = std::min(miny, a.y);
            minz = std::min(minz, a.z);
            maxx = std::max(maxx, a.x);
            maxy = std::max(maxy, a.y);
            maxz = std::max(maxz, a.z);
        }
        nx = (int)std::floor((maxx - minx) / cell) + 2;
        ny = (int)std::floor((maxy - miny) / cell) + 2;
        nz = (int)std::floor((maxz - minz) / cell) + 2;
        cells.assign((std::size_t)nx * ny * nz, {});
        for (std::size_t i = 0; i < atoms.size(); ++i) {
            int ix = (int)std::floor((atoms[i].x - minx) / cell);
            int iy = (int)std::floor((atoms[i].y - miny) / cell);
            int iz = (int)std::floor((atoms[i].z - minz) / cell);
            cells[((std::size_t)ix * ny + iy) * nz + iz].push_back((int)i);
        }
    }

    // true if any moving atom is closer than CLASH_MIN_DIST to a fixed atom
    bool clash(const std::vector<double>& x,
               const std::vector<double>& y,
               const std::vector<double>& z,
               const std::vector<Atom>& fixed) const {
        const double t2 = CLASH_MIN_DIST * CLASH_MIN_DIST;
        for (std::size_t i = 0; i < x.size(); ++i) {
            int ix = (int)std::floor((x[i] - minx) / cell);
            int iy = (int)std::floor((y[i] - miny) / cell);
            int iz = (int)std::floor((z[i] - minz) / cell);
            if (ix < 0 || iy < 0 || iz < 0 || ix >= nx || iy >= ny || iz >= nz)
                continue;  // outside the fixed grid: cannot clash
            for (int dx = -1; dx <= 1; ++dx) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        int jx = ix + dx, jy = iy + dy, jz = iz + dz;
                        if (jx < 0 || jy < 0 || jz < 0 || jx >= nx || jy >= ny || jz >= nz)
                            continue;
                        for (int fi : cells[((std::size_t)jx * ny + jy) * nz + jz]) {
                            double dxv = x[i] - fixed[fi].x;
                            double dyv = y[i] - fixed[fi].y;
                            double dzv = z[i] - fixed[fi].z;
                            if (dxv * dxv + dyv * dyv + dzv * dzv < t2) return true;
                        }
                    }
                }
            }
        }
        return false;
    }
};

struct Rng {
    std::mt19937_64 gen;
    std::uniform_real_distribution<double> u01{0.0, 1.0};
    std::normal_distribution<double> gauss{0.0, 1.0};

    explicit Rng(unsigned long long seed)
        : gen(seed ? seed : std::random_device{}()) {}

    double uniform() { return u01(gen); }

    void unitVector(double& x, double& y, double& z) {
        for (;;) {
            x = gauss(gen);
            y = gauss(gen);
            z = gauss(gen);
            double n = std::sqrt(x * x + y * y + z * z);
            if (n > 1e-12) {
                x /= n; y /= n; z /= n;
                return;
            }
        }
    }

    // uniform random rotation (Shoemake quaternion); 3x3 row-major
    void uniformRot(double R[9]) {
        double u = uniform();
        double th = 6.283185307179586 * uniform();
        double ph = 6.283185307179586 * uniform();
        double su = std::sqrt(1.0 - u), sq = std::sqrt(u);
        double w = su * std::cos(th), x = su * std::sin(th);
        double y = sq * std::cos(ph), z = sq * std::sin(ph);
        R[0] = 1 - 2 * (y * y + z * z); R[1] = 2 * (x * y - w * z); R[2] = 2 * (x * z + w * y);
        R[3] = 2 * (x * y + w * z);     R[4] = 1 - 2 * (x * x + z * z); R[5] = 2 * (y * z - w * x);
        R[6] = 2 * (x * z - w * y);     R[7] = 2 * (y * z + w * x);     R[8] = 1 - 2 * (x * x + y * y);
    }
};

void writeDimer(const std::string& path,
                const std::vector<Atom>& fixed,
                const std::vector<Atom>& moving,
                const std::vector<double>& nx,
                const std::vector<double>& ny,
                const std::vector<double>& nz) {
    std::ofstream out(path);
    if (!out) {
        std::cerr << "ERROR: cannot write " << path << "\n";
        std::exit(1);
    }
    for (const Atom& a : fixed) out << a.line << "\n";
    char buf[64];
    for (std::size_t i = 0; i < moving.size(); ++i) {
        std::snprintf(buf, sizeof buf, "%8.3f%8.3f%8.3f", nx[i], ny[i], nz[i]);
        out << moving[i].line.substr(0, 30) << buf << moving[i].line.substr(54) << "\n";
    }
    out << "END\n";
}

void logRow(std::ofstream& log, const char* poseId, const char* phase,
            int cluster, int rot, double dirx, double diry, double dirz,
            double dist, double tx, double ty, double tz, const double R[9],
            double cx, double cy, double cz, const char* status) {
    char buf[1024];
    std::snprintf(buf, sizeof buf,
        "%s\t%s\t%d\t%d\t%.4f\t%.6f\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\t"
        "%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t"
        "%.4f\t%.4f\t%.4f\t%s\n",
        poseId, phase, cluster, rot, dist, dirx, diry, dirz, tx, ty, tz,
        R[0], R[1], R[2], R[3], R[4], R[5], R[6], R[7], R[8],
        cx, cy, cz, status);
    log << buf;
}

}  // namespace

int main(int argc, char** argv) {
    Options o;
    if (!parseArgs(argc, argv, o)) return 1;

    std::vector<Atom> fixed, moving;
    if (!readPdb(o.fixedPdb, fixed) || !readPdb(o.movingPdb, moving)) return 1;

    std::error_code ec;
    std::filesystem::create_directories(o.outdir, ec);
    if (ec) {
        std::cerr << "ERROR: cannot create " << o.outdir << ": " << ec.message() << "\n";
        return 1;
    }

    double fcx, fcy, fcz, mcx, mcy, mcz;
    massCenter(fixed, fcx, fcy, fcz);
    massCenter(moving, mcx, mcy, mcz);
    double nativeDist = std::sqrt((fcx - mcx) * (fcx - mcx) +
                                  (fcy - mcy) * (fcy - mcy) +
                                  (fcz - mcz) * (fcz - mcz));
    std::cout << "Fixed  monomer: " << fixed.size() << " atoms, mass center "
              << fcx << " " << fcy << " " << fcz << "\n";
    std::cout << "Moving monomer: " << moving.size() << " atoms, mass center "
              << mcx << " " << mcy << " " << mcz << "\n";
    std::cout << "Native center distance: " << nativeDist << " A\n";
    std::cout << "Clash threshold: " << CLASH_MIN_DIST << " A (compile-time constant)\n";
    std::cout << "Probing " << o.dmin << " A upward (" << o.probe
              << " attempts per distance), then " << o.attempt
              << " moving attempts at the first distance, scaled by (d/d0)^2, "
              << o.rots << " rotations per accepted position\n";

    Grid grid;
    grid.build(fixed);

    std::ofstream log(o.outdir + "/moves.tsv");
    std::ofstream lvl(o.outdir + "/levels.txt");
    if (!log || !lvl) {
        std::cerr << "ERROR: cannot write " << o.outdir << "/moves.tsv or levels.txt\n";
        return 1;
    }
    log << "pose_id\tphase\tcluster_id\trot\tdist\tdirx\tdiry\tdirz\ttx\tty\ttz\t"
           "r00\tr01\tr02\tr03\tr04\tr05\tr06\tr07\tr08\t"
           "cx\tcy\tcz\tstatus\n";
    log.setf(std::ios::fixed);
    lvl << "distance\tphase\tattempts\taccepted\tsuccess_ratio\n";
    lvl.setf(std::ios::fixed);
    lvl.precision(4);

    Rng rng(o.seed);
    std::vector<double> nx(moving.size()), ny(moving.size()), nz(moving.size());
    char name[64];
    std::atomic<long long> totalAttempts{0}, totalAccepted{0};

    // move the moving monomer to (dir, dist, rotation) around the fixed center
    auto transform = [&](double dirx, double diry, double dirz, double dist,
                         const double R[9], double& cx, double& cy, double& cz) {
        cx = fcx + dist * dirx;
        cy = fcy + dist * diry;
        cz = fcz + dist * dirz;
        for (std::size_t i = 0; i < moving.size(); ++i) {
            double dx = moving[i].x - mcx;
            double dy = moving[i].y - mcy;
            double dz = moving[i].z - mcz;
            nx[i] = R[0] * dx + R[1] * dy + R[2] * dz + cx;
            ny[i] = R[3] * dx + R[4] * dy + R[5] * dz + cy;
            nz[i] = R[6] * dx + R[7] * dy + R[8] * dz + cz;
        }
    };

    // ---- native pose: no move ----
    {
        double I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        transform(0, 0, 0, 0, I, nx[0], ny[0], nz[0]);  // identity (unused values)
        for (std::size_t i = 0; i < moving.size(); ++i) {
            nx[i] = moving[i].x;
            ny[i] = moving[i].y;
            nz[i] = moving[i].z;
        }
        writeDimer(o.outdir + "/pose_0000_0000.pdb", fixed, moving, nx, ny, nz);
        logRow(log, "pose_0000_0000", "native", 0, 0, 0, 0, 0, nativeDist, 0, 0, 0, I,
               mcx, mcy, mcz, "native");
    }

    // ---- probing: distances too close never succeed, so walk upward
    //      from --dmin in 2-A steps until the first clash-free attempt (d0) ----
    int dminI = (int)std::ceil(o.dmin);
    int dmaxI = (int)std::floor(o.dmax);
    int d0 = -1, clusterId = 1;
    std::vector<double> d0dir(3), d0R(9);
    for (int d = dminI; d <= dmaxI && d0 < 0; d += 2) {
        int ok = 0;
        for (int a = 1; a <= o.probe && d0 < 0; ++a) {
            double dirx, diry, dirz, R[9], cx, cy, cz;
            rng.unitVector(dirx, diry, dirz);
            rng.uniformRot(R);
            transform(dirx, diry, dirz, (double)d, R, cx, cy, cz);
            ++totalAttempts;
            if (grid.clash(nx, ny, nz, fixed)) {
                logRow(log, "-", "probe", 0, 0, dirx, diry, dirz, (double)d,
                       0, 0, 0, R, cx, cy, cz, "rejected");
            } else {
                d0 = d;
                d0dir = {dirx, diry, dirz};
                d0R[0] = R[0]; d0R[1] = R[1]; d0R[2] = R[2];
                d0R[3] = R[3]; d0R[4] = R[4]; d0R[5] = R[5];
                d0R[6] = R[6]; d0R[7] = R[7]; d0R[8] = R[8];
                ok = 1;
                std::snprintf(name, sizeof name, "%04d_%04d_%d.pdb", clusterId, 1, d0);
                writeDimer(o.outdir + "/" + name, fixed, moving, nx, ny, nz);
                logRow(log, name, "probe", clusterId, 1, dirx, diry, dirz, (double)d0,
                       0, 0, 0, R, fcx + d0 * dirx, fcy + d0 * diry, fcz + d0 * dirz, "accepted");
                ++totalAccepted;
            }
        }
        lvl << d << '\t' << (d0 < 0 ? "probe" : "probe") << '\t' << o.probe << '\t'
            << ok << '\t' << (double)ok / o.probe << '\n';
        if (d0 < 0)
            std::cout << "probe distance " << d << " A: no success in "
                      << o.probe << " attempts\n";
    }
    if (d0 < 0) {
        std::cerr << "ERROR: no clash-free pose found up to " << dmaxI
                  << " A — increase --dmax or check the inputs\n";
        return 1;
    }
    std::cout << "First clash-free distance: d0 = " << d0 << " A\n";

    // ---- sphere-area-ratio distribution over 2-A shells ----
    // n(d) = N * (d/d0)^2 : N attempts at the first distance d0, more
    // attempts at farther distances (proportional to the sphere area)
    std::vector<int> count(dmaxI + 1, 0);
    {
        long long total = 0;
        for (int d = d0; d <= dmaxI; d += 2) {
            count[d] = (int)std::llround((double)o.attempt * (double)(d * d) / (double)(d0 * d0));
            if (count[d] < 0) count[d] = 0;
            total += count[d];
        }
        std::cout << "Moving attempts per distance: " << count[d0];
        for (int d = d0 + 2; d <= dmaxI; d += 2) std::cout << ", " << count[d];
        std::cout << " (total positions: " << total << ", x " << o.rots
                  << " rotations = " << total * o.rots << " conformations)\n";
    }

    // ---- cluster 1: the probing success + the remaining rotations ----
    for (int r = 2; r <= o.rots; ++r) {
        double R[9];
        rng.uniformRot(R);
        double cx, cy, cz;
        transform(d0dir[0], d0dir[1], d0dir[2], (double)d0, R, cx, cy, cz);
        ++totalAttempts;
        if (grid.clash(nx, ny, nz, fixed)) {
            std::snprintf(name, sizeof name, "%04d_%04d_%d", clusterId, r, d0);
            logRow(log, name, "mc", clusterId, r, d0dir[0], d0dir[1], d0dir[2],
                   (double)d0, 0, 0, 0, R, cx, cy, cz, "rejected");
        } else {
            std::snprintf(name, sizeof name, "%04d_%04d_%d.pdb", clusterId, r, d0);
            writeDimer(o.outdir + "/" + name, fixed, moving, nx, ny, nz);
            logRow(log, name, "mc", clusterId, r, d0dir[0], d0dir[1], d0dir[2],
                   (double)d0, 0, 0, 0, R, cx, cy, cz, "accepted");
            ++totalAccepted;
        }
    }

    // ---- Monte Carlo over the remaining positions (OpenMP parallel) ----
    // cluster IDs are assigned sequentially FIRST so they stay deterministic;
    // then each position is an independent task (own RNG, own buffers)
    std::vector<std::pair<int, int>> tasks;   // (distance, clusterId)
    {
        int cid = 1;   // cluster 1 = the probing success
        for (int d = d0; d <= dmaxI; d += 2) {
            int start = (d == d0) ? 1 : 0;
            for (int p = start; p < count[d]; ++p)
                tasks.push_back({d, ++cid});
        }
    }
    std::vector<long long> att(dmaxI + 1, 0), acc(dmaxI + 1, 0);
#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(o.threads)
#endif
    for (long long t = 0; t < (long long)tasks.size(); ++t) {
        const int d = tasks[t].first;
        const int cid = tasks[t].second;
        // unique seed per TASK (not per thread): every position must draw
        // its own random direction, otherwise all positions share the same
        // direction and the mass centers lie on a line
        unsigned long long tseed = o.seed
            ? (o.seed ^ (unsigned long long)(t + 1) * 0x9E3779B97F4A7C15ULL)
            : 0;   // seed 0 = random_device per task
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        Rng rng(tseed);
        std::vector<double> pnx(moving.size()), pny(moving.size()), pnz(moving.size());
        char pname[64];
        // per-thread log part (no locking on the shared log)
        char part[128];
        std::snprintf(part, sizeof part, "%s/moves_%03d.tsv.part", o.outdir.c_str(), tid);
        std::ofstream plog(part, std::ios::app);
        if (!plog) {
            std::cerr << "ERROR: cannot write " << part << "\n";
            std::exit(1);
        }
        plog.setf(std::ios::fixed);
        double dirx, diry, dirz;
        rng.unitVector(dirx, diry, dirz);
        long long tatt = 0, tacc = 0;
        for (int r = 1; r <= o.rots; ++r) {
            double R[9];
            rng.uniformRot(R);
            double cx = fcx + d * dirx;
            double cy = fcy + d * diry;
            double cz = fcz + d * dirz;
            for (std::size_t i = 0; i < moving.size(); ++i) {
                double dx = moving[i].x - mcx;
                double dy = moving[i].y - mcy;
                double dz = moving[i].z - mcz;
                pnx[i] = R[0] * dx + R[1] * dy + R[2] * dz + cx;
                pny[i] = R[3] * dx + R[4] * dy + R[5] * dz + cy;
                pnz[i] = R[6] * dx + R[7] * dy + R[8] * dz + cz;
            }
            ++tatt;
            if (grid.clash(pnx, pny, pnz, fixed)) {
                std::snprintf(pname, sizeof pname, "%04d_%04d_%d", cid, r, d);
                logRow(plog, pname, "mc", cid, r, dirx, diry, dirz,
                       (double)d, 0, 0, 0, R, cx, cy, cz, "rejected");
            } else {
                std::snprintf(pname, sizeof pname, "%04d_%04d_%d.pdb", cid, r, d);
                writeDimer(o.outdir + "/" + pname, fixed, moving, pnx, pny, pnz);
                logRow(plog, pname, "mc", cid, r, dirx, diry, dirz,
                       (double)d, 0, 0, 0, R, cx, cy, cz, "accepted");
                ++tacc;
            }
        }
        plog.close();
        // merge this task's counters once (cheap compared to per-attempt atomics)
        #pragma omp atomic
        att[d] += tatt;
        #pragma omp atomic
        acc[d] += tacc;
        totalAttempts += tatt;
        totalAccepted += tacc;
    }
    // merge the per-thread log parts into moves.tsv
    for (int tid = 0; tid < o.threads; ++tid) {
        char part[128];
        std::snprintf(part, sizeof part, "%s/moves_%03d.tsv.part", o.outdir.c_str(), tid);
        std::ifstream pin(part);
        if (!pin) continue;
        log << pin.rdbuf();
        pin.close();
        std::remove(part);
    }
    // per-distance stats for the Monte Carlo phase (cluster 1 at d0 included)
    for (int d = d0; d <= dmaxI; d+=2) {
        long long a = att[d], c = acc[d];
        if (d == d0) { a += o.rots; /* cluster 1 rotations (probing success counted) */ }
        lvl << d << '\t' << "mc" << '\t' << a << '\t' << c << '\t'
            << (a ? (double)c / a : 0.0) << '\n';
    }

    log.close();
    lvl.close();

    std::cout << "Total: " << totalAccepted << "/" << totalAttempts
              << " accepted (" << (totalAttempts ? (double)totalAccepted / totalAttempts * 100 : 0)
              << "%), plus the native pose\n";
    std::cout << "Outputs: " << o.outdir << "/ (<cluster>_<rot>_<dist>.pdb, moves.tsv, levels.txt)\n";
    return 0;
}
