// mc_pose.cpp — two-step Monte Carlo pose generator for a dimer.
//
// Input : a fixed monomer PDB and a moving monomer PDB (any two chains;
//         they need not be identical, so hetero-dimers work too).
// Move  : the moving monomer is placed on a sphere AROUND THE FIXED
//         monomer's mass center, sampled in concentric shells (levels):
//           level 1: 10-20 A, level 2: 20-30 A, ... (--dmin..--dmax,
//           --levels shells; defaults 10..70 A, 6 shells of 10 A).
//         Two steps per pose:
//           step 1 - a POSITION is sampled: random direction x random
//                    distance within the level's shell, measured from the
//                    FIXED center; this decides the mass center of the
//                    moving monomer (--pos positions per level);
//           step 2 - for each position, --rots uniform random rotations
//                    around its own center are tried.
// Clash : any fixed/moving atom pair closer than CLASH_MIN_DIST (see the
//         compile-time constant below) rejects the pose: only clash-free
//         dimers are written.
// Output: <outdir>/<DIST>_MMMM_RRRR.pdb
//                    DIST = the moving distance (A, rounded to an integer) -
//                    this number is the "distance package" identifier,
//                    MMMM = global position id (uniqueness),
//                    RRRR = rotation id; rejected poses have no PDB
//         pose_0000_0000.pdb           (the native, unmoved dimer)
//         <outdir>/moves.tsv           every attempt: level, position,
//                                      direction, distance, translation,
//                                      rotation matrix, center, status
//         <outdir>/levels.txt          per level: attempts, accepted,
//                                      success ratio
//
// Usage:
//   mc_pose --fixed F.pdb --moving M.pdb --outdir DIR
//           [--levels N] [--pos N] [--rots N] [--dmin D] [--dmax D] [--seed S]

#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>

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
    int levels = 6;    // 10-A shells: 10-20, 20-30, ..., 60-70
    int pos = 10;      // --attempt: moving attempts (positions) per level
    int rots = 1000;   // rotations per position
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
        "  --levels <n>    number of distance shells (default 6: 10-20, ..., 60-70)\n"
        "  --attempt <n>   moving attempts per level - each samples a random\n"
        "                  direction + distance in the shell (default 10)\n"
        "  --rots <n>      rotations tried per moving attempt (default 1000)\n"
        "  --dmin <f>      inner shell radius, A (default 10)\n"
        "  --dmax <f>      outer shell radius, A (default 70)\n"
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
        else if (a == "--levels") { v = next(i, a.c_str()); if (!v) return false; o.levels = std::atoi(v); }
        else if (a == "--attempt") { v = next(i, a.c_str()); if (!v) return false; o.pos = std::atoi(v); }
        else if (a == "--rots") { v = next(i, a.c_str()); if (!v) return false; o.rots = std::atoi(v); }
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
    if (o.levels < 1 || o.pos < 1 || o.rots < 1 || o.dmax <= o.dmin || o.dmin < 0) {
        std::cerr << "ERROR: --levels/--pos/--rots must be positive and --dmax > --dmin >= 0\n";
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

void logRow(std::ofstream& log, const char* poseId, int level, int pos, int rot,
            double dirx, double diry, double dirz, double dist,
            double tx, double ty, double tz, const double R[9],
            double cx, double cy, double cz, const char* status) {
    char buf[1024];
    std::snprintf(buf, sizeof buf,
        "%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\t%.4f\t"
        "%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t"
        "%.4f\t%.4f\t%.4f\t%s\n",
        poseId, level, pos, rot, dirx, diry, dirz, dist, tx, ty, tz,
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
    std::cout << "Levels: " << o.levels << " shells " << o.dmin << "-" << o.dmax
              << " A around the fixed center, " << o.pos << " moving attempts x "
              << o.rots << " rotations each\n";

    Grid grid;
    grid.build(fixed);

    std::ofstream log(o.outdir + "/moves.tsv");
    std::ofstream lvl(o.outdir + "/levels.txt");
    if (!log || !lvl) {
        std::cerr << "ERROR: cannot write " << o.outdir << "/moves.tsv or levels.txt\n";
        return 1;
    }
    log << "pose_id\tlevel\tpos\trot\tdirx\tdiry\tdirz\tdist\ttx\tty\ttz\t"
           "r00\tr01\tr02\tr03\tr04\tr05\tr06\tr07\tr08\t"
           "cx\tcy\tcz\tstatus\n";
    log.setf(std::ios::fixed);
    lvl << "level\trange_A\tattempts\taccepted\tsuccess_ratio\n";
    lvl.setf(std::ios::fixed);
    lvl.precision(4);

    // native pose: no move
    {
        std::vector<double> nx(moving.size()), ny(moving.size()), nz(moving.size());
        for (std::size_t i = 0; i < moving.size(); ++i) {
            nx[i] = moving[i].x;
            ny[i] = moving[i].y;
            nz[i] = moving[i].z;
        }
        writeDimer(o.outdir + "/pose_0000_0000.pdb", fixed, moving, nx, ny, nz);
        double I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        logRow(log, "pose_0000_0000", 0, 0, 0, 0, 0, 0, nativeDist, 0, 0, 0, I,
               mcx, mcy, mcz, "native");
    }

    Rng rng(o.seed);
    std::vector<double> nx(moving.size()), ny(moving.size()), nz(moving.size());
    char name[64];
    int totalAccepted = 0, totalAttempts = 0;

    for (int level = 1; level <= o.levels; ++level) {
        double lo = o.dmin + (o.dmax - o.dmin) * (level - 1) / o.levels;
        double hi = o.dmin + (o.dmax - o.dmin) * level / o.levels;
        int accepted = 0;

        for (int p = 1; p <= o.pos; ++p) {
            int globalPos = (level - 1) * o.pos + p;

            // ---- step 1: sample a POSITION - random direction x random
            //      distance within the shell, around the FIXED center;
            //      this decides the moving monomer's mass center ----
            double dirx, diry, dirz;
            rng.unitVector(dirx, diry, dirz);
            double dist = lo + rng.uniform() * (hi - lo);
            double nx_c = fcx + dist * dirx;
            double ny_c = fcy + dist * diry;
            double nz_c = fcz + dist * dirz;
            double tx = nx_c - mcx, ty = ny_c - mcy, tz = nz_c - mcz;

            for (int r = 1; r <= o.rots; ++r) {
                ++totalAttempts;

                // ---- step 2: uniform random rotation around its own center ----
                double R[9];
                rng.uniformRot(R);

                for (std::size_t i = 0; i < moving.size(); ++i) {
                    double dx = moving[i].x - mcx;
                    double dy = moving[i].y - mcy;
                    double dz = moving[i].z - mcz;
                    nx[i] = R[0] * dx + R[1] * dy + R[2] * dz + nx_c;
                    ny[i] = R[3] * dx + R[4] * dy + R[5] * dz + ny_c;
                    nz[i] = R[6] * dx + R[7] * dy + R[8] * dz + nz_c;
                }

                // ---- clash check: keep only clash-free dimers ----
                if (grid.clash(nx, ny, nz, fixed)) {
                    std::snprintf(name, sizeof name, "%.0f_%04d_%04d", dist, globalPos, r);
                    logRow(log, name, level, globalPos, r, dirx, diry, dirz, dist,
                           tx, ty, tz, R, nx_c, ny_c, nz_c, "rejected");
                    continue;
                }

                std::snprintf(name, sizeof name, "%.0f_%04d_%04d.pdb", dist, globalPos, r);
                writeDimer(o.outdir + "/" + name, fixed, moving, nx, ny, nz);
                logRow(log, name, level, globalPos, r, dirx, diry, dirz, dist,
                       tx, ty, tz, R, nx_c, ny_c, nz_c, "accepted");
                ++accepted;
            }
        }

        double ratio = (double)accepted / (o.pos * o.rots);
        lvl << level << '\t' << lo << '-' << hi << '\t' << (o.pos * o.rots) << '\t'
            << accepted << '\t' << ratio << '\n';
        std::cout << "level " << level << " (" << lo << "-" << hi
                  << " A): accepted " << accepted << "/" << (o.pos * o.rots)
                  << " (" << ratio * 100 << "%)\n";
        totalAccepted += accepted;
    }
    log.close();
    lvl.close();

    std::cout << "Total: " << totalAccepted << "/" << totalAttempts
              << " accepted (" << (double)totalAccepted / totalAttempts * 100
              << "%), plus the native pose\n";
    std::cout << "Outputs: " << o.outdir << "/ (<dist>_<pos>_<rot>.pdb, moves.tsv, levels.txt)\n";
    return 0;
}
