#include "mcp/black_scholes.hpp"
#include "mcp/market.hpp"
#include "mcp/option_type.hpp"
#include "mcp/path_generator.hpp"
#include "mcp/payoff.hpp"
#include "mcp/pricer.hpp"

#include <cstddef>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <array>
#include <cmath>
#include <fstream>
#include <string>

int main(int argc, char* argv[])
{
    try {
        // Output CSV: path from argv[1] if given, otherwise results/convergence.csv
        // (relative to the folder the program is run from: run it from the project root).
        // Opened before the experiment so a bad path fails immediately.
        const std::string csv_path = (argc > 1) ? argv[1] : "results/convergence.csv";
        std::ofstream out(csv_path);
        if (!out) {
            std::cerr << "Error: cannot open " << csv_path << " for writing\n";
            return 1;
        }
        out << "num_paths,num_runs,rmse,mean_se,bias,seconds\n";
        out << std::setprecision(10);

        constexpr double spot = 100.0;
        constexpr double strike = 100.0;
        constexpr double rate = 0.05;
        constexpr double dividend = 0.0;
        constexpr double volatility = 0.2;
        constexpr double maturity = 1.0;

        const mcp::Market market { spot, rate, dividend, volatility };
        const double bs_call = mcp::option_price(market, strike, maturity, mcp::OptionType::Call);

        const mcp::GBMPathGenerator gtor(market, maturity, 1);
        const mcp::EuropeanOption call(strike, mcp::OptionType::Call);

        // For N different paths
        constexpr std::array<std::size_t, 10>
            grid = { 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000 };
        // For M different seeds
        constexpr std::size_t num_runs = 10000;
        std::uint64_t seed_count = 1;

        std::cout << std::setw(10) << "N"
                  << std::setw(12) << "RMSE"
                  << std::setw(12) << "mean SE"
                  << std::setw(10) << "RMSE/SE"
                  << std::setw(12) << "bias"
                  << std::setw(10) << "seconds" << '\n';

        for (const std::size_t num_paths : grid) {
            double sum_err = 0.0, sum_sq_err = 0.0, sum_se = 0.0, sum_seconds = 0.0; // fresh per N
            for (std::size_t i = 0; i < num_runs; ++i) {
                const mcp::MonteCarloPricer pricer(mcp::PricerConfig { .num_paths = num_paths, .seed = seed_count++ });
                const mcp::MCResult mc_result = pricer.price(gtor, call);
                const double e = mc_result.price - bs_call;
                sum_err += e;
                sum_sq_err += e * e;
                sum_se += mc_result.std_error;
                sum_seconds += mc_result.seconds;
            }
            const double rmse = std::sqrt(sum_sq_err / static_cast<double>(num_runs));
            const double mean_se = sum_se / static_cast<double>(num_runs);
            const double bias = sum_err / static_cast<double>(num_runs);

            out << num_paths << ',' << num_runs << ',' << rmse << ','
                << mean_se << ',' << bias << ',' << sum_seconds << '\n';

            std::cout << std::fixed
                      << std::setw(10) << num_paths
                      << std::setw(12) << std::setprecision(6) << rmse
                      << std::setw(12) << mean_se
                      << std::setw(10) << std::setprecision(3) << rmse / mean_se
                      << std::setw(12) << std::setprecision(6) << bias
                      << std::setw(10) << std::setprecision(3) << sum_seconds << std::endl;
        }

        std::cout << "Wrote " << csv_path << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}