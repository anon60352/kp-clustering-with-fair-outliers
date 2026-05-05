// This code was written with help from Claude

/**
 * Weighted version of the Iterative Rounding algorithm for
 * k-Clustering with Fair Outliers.
 *
 * Solves the weighted variant needed for FairCoreset output, where each client
 * has an integer weight w(j) representing multiple co-located copies (multiset
 * interpretation from Im et al. [Fast Noise Removal for k-Means Clustering]).
 *
 * Changes from unweighted version:
 *   - LP1 objective: Σ w(j) * d^p(i,j) * x_ij
 *   - LP1 constraint (b): Σ_i x_ij ≤ 1 (unchanged, x_ij is fraction of copies)
 *   - LP1 constraint (d): Σ_{i,j∈C_a} w(j) * x_ij ≥ m_a (weighted fairness)
 *   - LP_iter objective: weighted by w(j)
 *   - LP_iter constraint (5): Σ_{j∈C_full∩C_a} w(j) + Σ_{j∈C_part∩C_a} w(j)*y(F_j) ≥ m_a
 *   - Final rounding: greedily connect by cost until total weight reaches m_a,
 *     allowing partial connection of the last client (integer number of copies)
 *
 * Input format:
 *   num_client num_facility num_color k dim p tau
 *   m_1 m_2 ... m_{num_color}           (m_a = total weight to connect for color a)
 *   x_1 x_2 ... x_{dim} color weight    (per client: coordinates, color index, integer weight)
 *   y_1 y_2 ... y_{dim}                 (per facility: coordinates)
 *
 * Based on anon's implementation, with bug fixes and weighted extension.
 */

#include <bits/stdc++.h>
#include "gurobi_c++.h"

typedef std::vector<double> Coord;

const double EPS = 1e-7;

struct Color {
    int m; // total weight to connect for this color
};

struct Client {
    Coord coord;
    int color;
    int weight; // number of co-located copies (multiset interpretation)
};

struct Facility {
    Coord coord;
};

struct UnweightedClient{
    Coord coord;
    int color;
};

void read_coord(Coord &coord, int dim) {
    coord.resize(dim);
    for(auto &i : coord) {
        std::cin >> i;
    }
}

double euclidean_dist(const Coord &c1, const Coord &c2, int dim) {
    double a = 0;
    for(int i = 0; i < dim; ++i) {
        a += pow(c1[i] - c2[i], 2);
    }
    return sqrt(a);
}

double dist_p(const Coord &c1, const Coord &c2, int dim, int p) {
    return pow(euclidean_dist(c1, c2, dim), p);
}

inline bool double_eq(const double d1, const double d2) {
    return std::fabs(d1 - d2) < EPS;
}

inline bool double_geq(const double d1, const double d2) {
    return d1 > d2 - EPS;
}

bool F_intersect(const std::vector<std::set<std::pair<int,int>>> &F, int i, int j) {
    auto it_i = F[i].begin();
    auto it_j = F[j].begin();

    while(it_i != F[i].end() && it_j != F[j].end()) {
        if((*it_i) == (*it_j)) {
            return true;
        }

        if((*it_i) < (*it_j)) {
            ++it_i;
        } else {
            ++it_j;
        }
    }

    return false;
}

void update_c_star(std::set<int> &c_star, const std::vector<int> &l, const std::vector<std::set<std::pair<int,int>>> &F, const int j) {
    if(c_star.count(j)) {
        return;
    }

    std::vector<int> clients_to_remove;
    for(auto j1 : c_star) {
        if(F_intersect(F, j1, j)) {
            if(l[j1] <= l[j]) {
                return;
            }
            clients_to_remove.push_back(j1);
        }
    }

    for(auto j1 : clients_to_remove) {
        c_star.erase(j1);
    }

    c_star.insert(j);
}

double d_prime_p(const double alpha, const double tau, const int p, const int l) {
    if(l == -2) {
        return -1;
    }

    if(l == -1) {
        return 0;
    }

    return pow(alpha * pow(tau, l), p);
}

int main(int argc, char **argv) {

    auto start = std::chrono::steady_clock::now();

    GRBEnv env = GRBEnv(true);
    env.set(GRB_IntParam_OutputFlag, 0);
    env.start();

    int num_client, num_facility, num_color, k, dim, p;
    double tau;
    std::cin >> num_client >> num_facility >> num_color >> k >> dim >> p >> tau;

    std::vector<Color> colors(num_color);
    std::vector<Client> clients(num_client);
    std::vector<Facility> facilities(num_facility);

    std::vector<std::vector<int>> color_to_clients(num_color);

    for(auto &color : colors) {
        std::cin >> color.m;
    }

    // Read clients with weight
    for(int i = 0; i < num_client; ++i) {
        Client &client = clients[i];
        read_coord(client.coord, dim);
        std::cin >> client.color >> client.weight;

        color_to_clients[client.color].push_back(i);
    }

    for(auto &facility : facilities) {
        read_coord(facility.coord, dim);
    }

    // Compute Euclidean distances, scale so min non-zero distance >= 1
    double mn_euclid_dist = std::numeric_limits<double>::max();
    std::vector<std::vector<double>> euclid_d(num_facility, std::vector<double>(num_client));
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            euclid_d[i][j] = euclidean_dist(facilities[i].coord, clients[j].coord, dim);
            if(euclid_d[i][j] > EPS) {
                mn_euclid_dist = std::min(mn_euclid_dist, euclid_d[i][j]);
            }
        }
    }

    assert(mn_euclid_dist > EPS && "minimum non-zero distance between points is too small");
    if(mn_euclid_dist < 1.0 - EPS) {
        double scale_factor = 1.0 / mn_euclid_dist;
        for(int i = 0; i < num_facility; ++i) {
            for(int j = 0; j < num_client; ++j) {
                euclid_d[i][j] *= scale_factor;
            }
        }
    }

    // d[i][j] = d(i,j)^p (the unweighted cost per copy)
    std::vector<std::vector<double>> d(num_facility, std::vector<double>(num_client));
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            d[i][j] = pow(euclid_d[i][j], p);
        }
    }

    // ========== LP1: Weighted k-Clustering with Fair Outliers ==========
    std::vector<std::vector<GRBVar>> lp1_xs(num_facility, std::vector<GRBVar>(num_client));
    std::vector<GRBVar> lp1_ys(num_facility);

    GRBModel lp1 = GRBModel(env);

    // Objective: min Σ w(j) * d^p(i,j) * x_ij
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            // std::string var_name = "x " + std::to_string(i) + " " + std::to_string(j);
            // [Weighted] objective coefficient is w(j) * d^p(i,j)
            lp1_xs[i][j] = lp1.addVar(0.0,
                                         1.0,
                                         clients[j].weight * d[i][j],
                                         GRB_CONTINUOUS);
                                        //  var_name);
        }
    }

    for(int i = 0; i < num_facility; ++i) {
        // std::string var_name = "y " + std::to_string(i);
        lp1_ys[i] = lp1.addVar(0.0, 1.0, 0.0, GRB_CONTINUOUS); //, var_name);
    }

    // Constraint (a): Σ y_i <= k
    std::vector<double> one_coeffs(num_facility, 1.0);
    {
        GRBLinExpr expr {};
        expr.addTerms(one_coeffs.data(), lp1_ys.data(), num_facility);
        lp1.addConstr(expr <= k);
    }

    // Constraint (b): Σ_i x_ij <= 1 for all j (unchanged in weighted version)
    std::vector<GRBVar> client_xs(num_facility);
    for(int j = 0; j < num_client; ++j) {
        for(int i = 0; i < num_facility; ++i) {
            client_xs[i] = lp1_xs[i][j];
        }

        GRBLinExpr expr {};
        expr.addTerms(one_coeffs.data(), client_xs.data(), num_facility);
        lp1.addConstr(expr <= 1.0);
    }

    // Constraint (c): x_ij <= y_i
    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            lp1.addConstr(lp1_xs[i][j] <= lp1_ys[i]);
        }
    }

    // Constraint (d): Σ_{i, j∈C_a} w(j) * x_ij >= m_a  [Weighted fairness]
    for(int a = 0; a < num_color; ++a) {
        GRBLinExpr expr {};
        for(int i = 0; i < num_facility; ++i) {
            for(const auto j : color_to_clients[a]) {
                expr += clients[j].weight * lp1_xs[i][j];
            }
        }
        lp1.addConstr(expr >= colors[a].m);
    }

    lp1.optimize();

    if (lp1.get(GRB_IntAttr_Status) != GRB_OPTIMAL) {
        std::cout << "Linear optimizer finds no feasible real solutions, there is likely no feasible solution\n"
                     "Please check that there are enough clients of each color in the input\n";
        return 0;
    }

    // ========== Discretization ==========
    double ln_tau = std::log(tau);
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0, ln_tau);
    double ln_a = dis(gen), a = std::exp(ln_a);

    std::vector<std::vector<int>> d_prime_l(num_facility, std::vector<int>(num_client));

    for(int i = 0; i < num_facility; ++i) {
        for(int j = 0; j < num_client; ++j) {
            if(euclid_d[i][j] < EPS) {
                d_prime_l[i][j] = -1;
            } else {
                d_prime_l[i][j] = (int)(std::ceil((std::log(euclid_d[i][j]) - ln_a) / ln_tau));
            }
        }
    }

    // ========== Split Facilities ==========
    std::vector<std::set<std::pair<int,int>>> F(num_client);
    std::vector<int> num_colocated_facilities(num_facility);
    std::vector<int> l(num_client, -2);

    for(int i = 0; i < num_facility; ++i) {
        std::vector<int> j_in_increasing_xij_order(num_client);
        std::iota(j_in_increasing_xij_order.begin(), j_in_increasing_xij_order.end(), 0);
        std::sort(j_in_increasing_xij_order.begin(), j_in_increasing_xij_order.end(), [&](int j1, int j2) {
                                            return lp1_xs[i][j1].get(GRB_DoubleAttr_X) < lp1_xs[i][j2].get(GRB_DoubleAttr_X);
                                        });

        double prev_x = 0.0;
        bool first_nonzero = true;
        for(int j_idx = 0; j_idx < num_client; ++j_idx) {
            int j = j_in_increasing_xij_order[j_idx];
            double curr_x = lp1_xs[i][j].get(GRB_DoubleAttr_X);

            if (curr_x < EPS) {
                continue;
            }

            if(first_nonzero || !double_eq(curr_x, prev_x)) {
                num_colocated_facilities[i]++;
                first_nonzero = false;
            }

            for(int k = 0; k < num_colocated_facilities[i]; ++k) {
                F[j].insert({i, k});
            }

            l[j] = std::max(l[j], d_prime_l[i][j]);

            prev_x = curr_x;
        }
    }

    // ========== Iterative LP ==========
    std::set<int> c_full, c_part, c_star;

    for(int j = 0; j < num_client; ++j) {
        c_part.insert(j);
    }

    std::set<int> facilities_to_open;
    std::set<int> k_facilities_to_open;

    while(1) {
        GRBModel lp_iter = GRBModel(env);
        lp_iter.set(GRB_IntParam_Method, 1); // dual simplex for vertex solution

        std::map<std::pair<int,int>, GRBVar> y;

        for(int i = 0; i < num_facility; ++i) {
            for(int i1 = 0; i1 < num_colocated_facilities[i]; ++i1) {
                // std::string var_name = "y " + std::to_string(i) + " " + std::to_string(i1);
                std::pair<int,int> i2 = {i, i1};
                double obj = 0.0;

                // [Weighted] LP_iter objective for c_part: w(j) * d'^p(i,j)
                for(auto j : c_part) {
                    if(F[j].count(i2)) {
                        obj += clients[j].weight * d_prime_p(a, tau, p, d_prime_l[i][j]);
                    }
                }

                // [Weighted] LP_iter objective for c_full: w(j) * (d'^p(i,j) - D^p_{l_j})
                for(auto j : c_full) {
                    if(F[j].count(i2)) {
                        obj += clients[j].weight * (d_prime_p(a, tau, p, d_prime_l[i][j]) - d_prime_p(a, tau, p, l[j]));
                    }
                }

                y[i2] = lp_iter.addVar(0.0, 1.0, obj, GRB_CONTINUOUS); //, var_name);
            }
        }

        // Constraint (1): y(F) <= k
        one_coeffs.resize(y.size(), 1.0);
        std::vector<GRBVar> vars;
        GRBLinExpr expr {};
        for(const auto &[_, var] : y) {
            vars.push_back(var);
        }
        expr.addTerms(one_coeffs.data(), vars.data(), y.size());
        lp_iter.addConstr(expr <= k);

        // Constraint (2): y(F_j) = 1 for j in C*
        for(const auto j : c_star) {
            one_coeffs.resize(F[j].size(), 1);
            vars.clear();
            for(const auto &i: F[j]) {
                vars.push_back(y[i]);
            }
            expr.clear();
            expr.addTerms(one_coeffs.data(), vars.data(), F[j].size());
            lp_iter.addConstr(expr == 1.0);
        }

        // Constraint (3): y(B_j) <= 1 for j in C_full
        for(const auto j : c_full) {
            vars.clear();

            for(const auto &[i, i1] : F[j]) {
                if(d_prime_l[i][j] < l[j]) {
                    vars.push_back(y[{i, i1}]);
                }
            }

            if(vars.size()) {
                one_coeffs.resize(vars.size(), 1);
                expr.clear();
                expr.addTerms(one_coeffs.data(), vars.data(), vars.size());
                lp_iter.addConstr(expr <= 1.0);
            }
        }

        // Constraint (4): y(F_j) <= 1 for j in C_part
        for(const auto j : c_part) {
            one_coeffs.resize(F[j].size(), 1);
            vars.clear();
            for(const auto &i : F[j]) {
                vars.push_back(y[i]);
            }
            expr.clear();
            expr.addTerms(one_coeffs.data(), vars.data(), F[j].size());
            lp_iter.addConstr(expr <= 1.0);
        }

        // Constraint (5) [Weighted]:
        //   Σ_{j∈C_full∩C_a} w(j) + Σ_{j∈C_part∩C_a} w(j) * y(F_j) >= m_a
        std::vector<double> c_full_g_weight(num_color, 0.0);
        std::vector<GRBLinExpr> color_constraints(num_color);

        for(const auto j : c_full) {
            c_full_g_weight[clients[j].color] += clients[j].weight;
        }

        for(const auto j : c_part) {
            for(const auto &i : F[j]) {
                // [Weighted] Each y_i for this client contributes w(j) * y_i
                color_constraints[clients[j].color] += clients[j].weight * y[i];
            }
        }

        for(int g = 0; g < num_color; ++g) {
            lp_iter.addConstr(color_constraints[g] >= colors[g].m - c_full_g_weight[g]);
        }

        lp_iter.optimize();

        assert((lp_iter.get(GRB_IntAttr_Status) == GRB_OPTIMAL) && "lp iter is unexpectedly unfeasible; this is likely a bug in the program");

        // std::cout << "DEBUG:\n";
        // std::cout << "number of variables: " << y.size()<<'\n';

        // // constraint 6
        // int num_int_y = 0;
        // for(const auto &[k, var] : y) {
        //     double v = var.get(GRB_DoubleAttr_X);
        //     num_int_y += (v < EPS || v > 1 - EPS);
        // }
        // std::cout << "Constraint 6: " << num_int_y << " tight\n";

        // // Constraint (2): y(F_j) = 1 for j in C*
        // int num_tight = 0, num_frac_y = 0;
        // for(const auto j : c_star) {
        //     bool is_indp = 1;
        //     for(const auto &i: F[j]) {
        //         double v = y[i].get(GRB_DoubleAttr_X);
        //         is_indp = is_indp && (v < 1 - EPS);
        //     }

        //     if(is_indp) {
        //         ++num_tight;
        //         num_frac_y += F[j].size();
        //     }
        // }

        // std::cout << "Constraint 2: " << num_tight << " tight\n";

        // // constraint 1
        // double y_sum = 0.0;
        // for(const auto &[_, var] : y) {
        //     y_sum += var.get(GRB_DoubleAttr_X);
        // }
        // std::cout << "Constraint 1: " << (y_sum > k - EPS && (num_int_y + num_frac_y < y.size())) << " tight\n";

        // // Constraint (3): y(B_j) <= 1 for j in C_full
        // num_tight = 0;
        // for(const auto j : c_full) {
        //     double y_sum = 0.0;

        //     for(const auto &[i, i1] : F[j]) {
        //         if(d_prime_l[i][j] < l[j]) {
        //             y_sum += y[{i,i1}].get(GRB_DoubleAttr_X);
        //         }
        //     }

        //     num_tight += (y_sum > 1 - EPS);
        // }
        // std::cout << "Constraint 3: " << num_tight << " tight\n";

        // // Constraint (4): y(F_j) <= 1 for j in C_part
        // num_tight = 0;
        // for(const auto j : c_part) {
        //     double y_sum = 0.0;
        //     for(const auto &i : F[j]) {
        //         y_sum += y[i].get(GRB_DoubleAttr_X);
        //     }
        //     num_tight += (y_sum > 1 - EPS);
        // }
        // std::cout << "Constraint 4: " << num_tight << " tight\n";

        // std::cout << "END DEBUG\n";

        // Check for clients moving from c_part to c_full
        std::vector<int> c_part_to_erase;
        for(const auto j : c_part) {
            double yFj = 0.0;
            for(const auto &i : F[j]) {
                yFj += y[i].get(GRB_DoubleAttr_X);
            }
            if(double_geq(yFj, 1.0)) {
                c_part_to_erase.push_back(j);
                c_full.insert(j);
                update_c_star(c_star, l, F, j);
            }
        }

        bool end = c_part_to_erase.empty();
        for(const auto j : c_part_to_erase) {
            c_part.erase(j);
        }

        // Check for shrinking F_j of clients in c_full
        for(const auto j : c_full) {
            double yBj = 0.0;

            int mx_lj1 = -1, lj = l[j];
            for(const auto &[i, i1] : F[j]) {
                double y_value = y[{i, i1}].get(GRB_DoubleAttr_X);
                if(y_value > EPS && d_prime_l[i][j] < lj) {
                    yBj += y_value;
                    mx_lj1 = std::max(d_prime_l[i][j], mx_lj1);
                }
            }

            if(yBj > 1.0 - EPS && mx_lj1 < lj) {

                // Claude claims that finding the furthest open facility when y(B_j) = 1 is not the same
                // as finding the closest l'_j that y(F'_j) = 1
                // I am convinced that my approach is correct, but adding this check in case
                assert(yBj < 1 + EPS);
                end = false;

                l[j] = mx_lj1;
                std::vector<std::pair<int,int>> Fj_to_erase;
                for(const auto &[i, i1] : F[j]) {
                    if(d_prime_l[i][j] > mx_lj1) {
                        Fj_to_erase.push_back({i, i1});
                    }
                }
                for(const auto &i : Fj_to_erase) {
                    F[j].erase(i);
                }
                update_c_star(c_star, l, F, j);
            }

        }

        if(end) {
            std::vector<std::pair<double,int>> open_facilities; // (y_i, i) pairs
            for(int i = 0; i < num_facility; ++i) {
                for(int i1 = 0; i1 < num_colocated_facilities[i]; ++i1) {
                    double y_i = y[{i, i1}].get(GRB_DoubleAttr_X);
                    if(y_i > EPS) {
                        open_facilities.push_back({y_i, i});
                    }
                }
            }
            std::sort(open_facilities.rbegin(), open_facilities.rend());
            for(auto &[_, i] : open_facilities) {
                facilities_to_open.insert(i);
                if(k_facilities_to_open.size() < k) {
                    k_facilities_to_open.insert(i);
                }
            }
            break;
        }
    }

    // ========== Final rounding: weighted client connection ==========
    assert(k_facilities_to_open.size() <= k);

    std::cout << "open facilities:";
    for(auto i : facilities_to_open) {
        std::cout << ' ' << i;
    }
    std::cout << '\n';
    std::cout << "num facilities opened: " << facilities_to_open.size()
              << " (k=" << k << ", violation=" << (int)facilities_to_open.size() - k << ")\n";

    std::cout << "prune to k facilities:";
    for(auto i : k_facilities_to_open) {
        std::cout << ' ' << i;
    }
    std::cout << '\n';
    std::cout << "num facilities opened: " << k_facilities_to_open.size()
              << " (k=" << k << ", violation=" << (int)k_facilities_to_open.size() - k << ")\n";

    std::vector<std::vector<std::pair<double,int>>> color_to_cost(num_color); // store (cost, weight)

    for(int j = 0; j < num_client; ++j) {
        double mn_cost = DBL_MAX;
        for(const auto i : facilities_to_open) {
            mn_cost = std::min(mn_cost, dist_p(clients[j].coord, facilities[i].coord, dim, p));
        }
        color_to_cost[clients[j].color].push_back({mn_cost, clients[j].weight});
    }

    double total_cost = 0.0;
    for(int a = 0; a < num_color; ++a) {
        std::sort(color_to_cost[a].begin(), color_to_cost[a].end());
        int remaining_weight = colors[a].m;
        for(const auto &[cost, weight] : color_to_cost[a]) {
            int w = std::min(weight, remaining_weight);
            remaining_weight -= w;
            total_cost += w * cost;

            if(remaining_weight == 0) break;
        }

        if(remaining_weight > 0) {
            std::cerr << "Warning: could not connect enough weight for color " << a
                      << " (shortfall: " << remaining_weight << ")\n";
        }
    }
    std::cout << "Total cost of connecting clients for weighted instance: " << total_cost << '\n';

    int num_uclient, num_ucolor;
    std::cin >> num_uclient >> num_ucolor;
    std::vector<UnweightedClient> uclients(num_uclient);
    std::vector<Color> ucolors(num_ucolor);
    for(int a = 0; a < num_ucolor; ++a) {
        std::cin >> ucolors[a].m;
    }

    for(int j = 0; j < num_uclient; ++j) {
        UnweightedClient &client = uclients[j];
        read_coord(client.coord, dim);
        std::cin >> client.color;
    }

    std::vector<std::vector<std::pair<double, std::pair<int,int>>>> ucolor_to_cost(num_ucolor); // (cost, (client idx, facility_idx))
    std::vector<std::vector<std::pair<double, std::pair<int,int>>>> ucolor_to_cost_k(num_ucolor);

    std::vector<int> labels(num_uclient, -1);
    std::vector<int> labels_k(num_uclient, -1);

    for(int j = 0; j < num_uclient; ++j) {
        double mn_cost = DBL_MAX;
        int mn_fac = -1;
        for(const auto i : facilities_to_open) {
            double cur_cost = std::min(mn_cost, dist_p(uclients[j].coord, facilities[i].coord, dim, p));
            if(cur_cost < mn_cost) {
                mn_cost = cur_cost;
                mn_fac = i;
            }
        }
        ucolor_to_cost[uclients[j].color].push_back({mn_cost, {j, mn_fac}});

        mn_cost = DBL_MAX;
        mn_fac = -1;
        for(const auto i : k_facilities_to_open) {
            double cur_cost = std::min(mn_cost, dist_p(uclients[j].coord, facilities[i].coord, dim, p));
            if(cur_cost < mn_cost) {
                mn_cost = cur_cost;
                mn_fac = i;
            }
        }
        ucolor_to_cost_k[uclients[j].color].push_back({mn_cost, {j, mn_fac}});
    }

    double total_ucost = 0.0, total_ucost_k = 0.0;
    for(int a = 0; a < num_ucolor; ++a) {
        std::sort(ucolor_to_cost[a].begin(), ucolor_to_cost[a].end());
        std::sort(ucolor_to_cost_k[a].begin(), ucolor_to_cost_k[a].end());
        int l = ucolors[a].m;
        if(ucolor_to_cost[a].size() < l) {
            std::cerr << "Warning: could not connect enough clients for color " << a
                      << " (shortfall: " << (l - ucolor_to_cost[a].size()) << ")\n";
            l = ucolor_to_cost[a].size();
        }
        for(int j = 0; j < l; ++j) {
            total_ucost += ucolor_to_cost[a][j].first;
            labels[ucolor_to_cost[a][j].second.first] = ucolor_to_cost[a][j].second.second;

            total_ucost_k += ucolor_to_cost_k[a][j].first;
            labels_k[ucolor_to_cost_k[a][j].second.first] = ucolor_to_cost_k[a][j].second.second;
        }
    }
    std::cout << "Total cost of connecting clients for unweighted instance: " << std::setprecision(17) << total_ucost << '\n';
    std::cout << "Total cost of connecting clients for unweighted, pruned instance: " << std::setprecision(17) << total_ucost_k << '\n';

    auto end = std::chrono::steady_clock::now();
    long long elapsed_ms = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "elapsed_ms: " << elapsed_ms << '\n';

    std::cout << "RESULT: { elapsed_ms: " << elapsed_ms  << ", violation: " << (int)facilities_to_open.size() - k << ", iterative_rounding_cost: " << total_ucost << ", iterative_rounding_capped_cost: " << total_ucost_k << "}\n";

    std::cout << "iterative rounding labels:\n";
    for(auto i : labels) std::cout << i << ' ';
    std::cout << '\n';

    std::cout << "iterative rounding capped labels:\n";
    for(auto i : labels_k) std::cout << i << ' ';
    std::cout << '\n';

    return 0;
}