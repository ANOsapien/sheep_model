

#define _USE_MATH_DEFINES
#include <iostream>
#include <vector>
#include <fstream>
#include <random>
#include <cmath>
#include <algorithm>
#include <chrono>
#include <cassert>
using namespace std;

// =============== PARAMETERS ===============
const double v0   = 1.0;
const double mu   = 1.0;
const double tau  = 1.0;
const double R0   = 1.0;
const double Req  = 5.0/6.0;
const double Frep = 30.0;
const double Fadh = 0.75;
const double alpha_CF=5;

const double wall_x = -1.0;   // Position of vertical line wall (-1 means disabled, set to L/2 for center)
const double wall_thickness = 0.2;  // Thickness of repulsive zone around wall
const double Fwall = 50.0;    // Wall repulsion force strength (tune this!)


const double dt = 0.05;
const int STEPS = 25000;
const int BURN_IN_STEPS = 20000;
const int RUNS = 4;
const int SAVE_FREQ = 10; // Save every N steps after burn-in

// =============== GLOBALS for neighbor list ===============
double L;
int nCells;
double cell_size;

// =============== PARTICLE STRUCT ===============
struct Particle {
    double x, y;
    double theta_n;
    double vx, vy;
};

// =============== UTILITIES ===============
inline void wrap_position(double &x, double &y) {
    if (x < 0) x += L;
    if (x >= L) x -= L;
    if (y < 0) y += L;
    if (y >= L) y -= L;
}

// inline void wrap_position(double &x, double &y) {
//     // Reflective boundaries in x
//     if (x < 0) {
//         x = -x;  // Reflect position
//     } else if (x > L) {
//         x = 2 * L - x;  // Reflect from right wall
//     }

//     // Periodic boundaries in y
//     if (y < 0) y += L;
//     if (y >= L) y -= L;
// }



inline void wrap_distance(double &dx, double &dy) {
    if (dx >  L/2) dx -= L;
    if (dx < -L/2) dx += L;
    if (dy >  L/2) dy -= L;
    if (dy < -L/2) dy += L;
}

inline int mod_wrap(int idx, int m) {
    int r = idx % m;
    if (r < 0) r += m;
    return r;
}

// =============== FORCE ===============
inline pair<double,double> pairwise_force(double xi, double yi, double xj, double yj) {
    double dx = xj - xi;
    double dy = yj - yi;
    wrap_distance(dx, dy);
    double d2 = dx*dx + dy*dy;
    if (d2 < 1e-24) return {0.0, 0.0};
    double d = sqrt(d2);
    if (d >= R0) return {0.0, 0.0};

    double Fmag;
    if (d < Req) {
        Fmag = Frep * (d - Req) / Req;
    } else {
        Fmag = -Fadh * (d - Req) / (R0 - Req);
    }
    double invd = 1.0/d;
    return {Fmag * dx * invd, Fmag * dy * invd};
}

// =============== ORDER PARAMETER ===============
double compute_order(const vector<Particle>& p) {
    double sx = 0.0, sy = 0.0;
    for (const auto &q : p) {
        double sp = sqrt(q.vx*q.vx + q.vy*q.vy);
        if (sp > 1e-12) {
            sx += q.vx / sp;
            sy += q.vy / sp;
        }
    }
    return sqrt(sx*sx + sy*sy) / p.size();
}

// =============== SAVE SNAPSHOT ===============
void save_snapshot(ofstream &fout, const vector<Particle>& P, int frame) {
    fout << "FRAME " << frame << "\n";
    for (const auto &p : P) {
        fout << p.x << " " << p.y << " " << p.theta_n << " " 
             << p.vx << " " << p.vy << "\n";
    }
    fout.flush();
}

// =============== INITIALIZE ===============
vector<Particle> initialize(int N, mt19937 &rng) {
    int nSide = ceil(sqrt(N));
    double dx = L / nSide;

    uniform_real_distribution<double> ang(0.0, 2 * M_PI);
    vector<Particle> P(N);

    int idx = 0;
    for (int i = 0; i < nSide && idx < N; i++) {
        for (int j = 0; j < nSide && idx < N; j++) {
            P[idx].x = (i + 0.5) * dx;
            P[idx].y = (j + 0.5) * dx;
            P[idx].theta_n = ang(rng);
            P[idx].vx = v0 * cos(P[idx].theta_n);
            P[idx].vy = v0 * sin(P[idx].theta_n);
            idx++;
        }
    }
    return P;
}

// =============== NEIGHBOR LIST ===============
void build_cell_list(const vector<Particle>& P, vector<vector<int>>& cell_list) {
    int total = nCells * nCells;
    cell_list.assign(total, {});
    
    int avg = max(1, int(P.size() / (total)));
    for (int i=0;i<total;i++) cell_list[i].reserve(avg+1);

    for (int i=0;i<(int)P.size(); ++i) {
        int cx = int(floor(P[i].x / cell_size));
        int cy = int(floor(P[i].y / cell_size));
        if (cx < 0) cx = 0;
        if (cx >= nCells) cx = nCells - 1;
        if (cy < 0) cy = 0;
        if (cy >= nCells) cy = nCells - 1;
        int idx = cy * nCells + cx;
        assert(idx >= 0 && idx < total);
        cell_list[idx].push_back(i);
    }
}

// =============== UPDATE STEP ===============
// const double alpha_CF = 0.5;  // Contact force coupling strength (tune this!)

// =============== FIXED UPDATE STEP ===============

// =============== FIXED UPDATE STEP ===============
void update_step(vector<Particle>& P, double eta, mt19937 &rng,
                 vector<vector<int>>& cell_list) {
    int N = (int)P.size();

    build_cell_list(P, cell_list);

    // Force vectors (pairwise forces like before)
    static vector<pair<double,double>> forces;
    forces.assign(N, {0.0, 0.0});

    // Contact force vectors (new)
    static vector<pair<double,double>> JCF;
    JCF.assign(N, {0.0, 0.0});

    double noise_range = eta * sqrt(dt) / 2.0;
    uniform_real_distribution<double> noise_dist(-noise_range, noise_range);

    // ========== COMPUTE PAIRWISE FORCES AND CONTACT FORCES ==========
    for (int cx = 0; cx < nCells; ++cx) {
        for (int cy = 0; cy < nCells; ++cy) {
            int cindex = cy * nCells + cx;
            const auto &plist = cell_list[cindex];
            
            for (int ddx = -1; ddx <= 1; ++ddx) {
                int ncx = mod_wrap(cx + ddx, nCells);
                for (int ddy = -1; ddy <= 1; ++ddy) {
                    int ncy = mod_wrap(cy + ddy, nCells);
                    int nindex = ncy * nCells + ncx;
                    const auto &nlist = cell_list[nindex];

                    for (int i : plist) {
                        for (int j : nlist) {
                            if (i >= j) continue;  // Each pair only once

                            double dx = P[j].x - P[i].x;
                            double dy = P[j].y - P[i].y;
                            wrap_distance(dx, dy);
                            double d2 = dx*dx + dy*dy;
                            
                            if (d2 < 1e-24) continue;
                            double d = sqrt(d2);
                            
                            // ===== PAIRWISE FORCE (repulsive/adhesive) =====
                            if (d < R0) {
                                double Fmag;
                                if (d < Req) {
                                    Fmag = Frep * (d - Req) / Req;
                                } else {
                                    Fmag = -Fadh * (d - Req) / (R0 - Req);
                                }
                                double invd = 1.0 / d;
                                double Fx = Fmag * dx * invd;
                                double Fy = Fmag * dy * invd;
                                
                                forces[i].first  += Fx;
                                forces[i].second += Fy;
                                forces[j].first  -= Fx;
                                forces[j].second -= Fy;
                            }
                            
                            // ===== CONTACT FORCE (chirality) =====
                            if (d <= R0) {
                                double dxn = dx / d;
                                double dyn = dy / d;

                                // neighbor j's polarity
                                double qjx = cos(P[j].theta_n);
                                double qjy = sin(P[j].theta_n);

                                double dot = dxn * qjx + dyn * qjy;
                                double weight = 0.5 * (1.0 + dot);  // [0, 1]

                                // Accumulate CF vector for particle i from j
                                JCF[i].first  += weight * dxn;
                                JCF[i].second += weight * dyn;
                                
                                // Newton's 3rd law: j receives opposite contribution
                                // (optional: you can comment this out if you want asymmetry)
                                // JCF[j].first  -= weight * dxn;
                                // JCF[j].second -= weight * dyn;
                            }
                        }
                    }
                }
            }
        }
    }

    // ========== UPDATE VELOCITIES (from pairwise forces) ==========
    for (int i = 0; i < N; ++i) {
        double sx = v0 * cos(P[i].theta_n);
        double sy = v0 * sin(P[i].theta_n);
        P[i].vx = mu * (sx + forces[i].first);
        P[i].vy = mu * (sy + forces[i].second);
    }

    // ========== SCALE CONTACT FORCES ==========
    for (int i = 0; i < N; ++i) {
        JCF[i].first  *= alpha_CF;
        JCF[i].second *= alpha_CF;
    }

    // ========== UPDATE ANGLES (velocity alignment + contact force) ==========
    vector<double> new_theta(N);
    for (int i = 0; i < N; ++i) {
        double vmag = sqrt(P[i].vx*P[i].vx + P[i].vy*P[i].vy);
        double noise = noise_dist(rng);

        // Polarity unit vector and its perpendicular
        double nx = cos(P[i].theta_n);
        double ny = sin(P[i].theta_n);
        double nperp_x = -ny;
        double nperp_y = nx;

        // Torque from contact force (CF): projection onto perpendicular
        double torque_CF = JCF[i].first * nperp_x + JCF[i].second * nperp_y;

        if (vmag > 1e-12) {
            double vxn = P[i].vx / vmag;
            double vyn = P[i].vy / vmag;
            double cross = nx * vyn - ny * vxn;  // sin(angle between v and theta)
            double relax = cross;
            
            // Combine velocity-alignment torque and contact-force torque
            new_theta[i] = P[i].theta_n + dt * ((relax + torque_CF) / tau) + noise;
        } else {
            // No velocity, only contact force torque
            new_theta[i] = P[i].theta_n + dt * (torque_CF / tau) + noise;
        }
    }

    // ========== UPDATE POSITIONS AND ANGLES ==========
    for (int i = 0; i < N; ++i) {
        P[i].theta_n = new_theta[i];
        P[i].x += P[i].vx * dt;
        P[i].y += P[i].vy * dt;
        wrap_position(P[i].x, P[i].y);
    }
}



// =============== RUN SIMULATION ===============
void run_simulation(int N, double rho, double eta, mt19937 &rng) {
    L = sqrt(N / rho);
    cell_size = R0*1.05;
    nCells = max(3, int(floor(L / cell_size)));

    vector<Particle> P = initialize(N, rng);
    vector<vector<int>> cell_list;

    ofstream fout("simulation_data.txt");
    fout << "# N=" << N << " rho=" << rho << " eta=" << eta << " L=" << L << "\n";

    int frame = 0;
    for (int step = 0; step < STEPS; ++step) {
        update_step(P, eta, rng, cell_list);
        if (step >= BURN_IN_STEPS && (step - BURN_IN_STEPS) % SAVE_FREQ == 0) {
            save_snapshot(fout, P, frame++);
        }
    }
    fout.close();
    cout << "Simulation complete. Saved " << frame << " frames to simulation_data.txt\n";
}

// =============== MAIN ===============
int main() {
    random_device rd;
    mt19937 rng(rd());

    const int N = 1000;
    const double rho = 0.5;
    const double eta = 0.1;

    run_simulation(N, rho, eta, rng);
    return 0;
}