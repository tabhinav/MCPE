#include "mcp/black_scholes.hpp"
#include "mcp/market.hpp"
#include "mcp/option_type.hpp"
#include "mcp/path_generator.hpp"
#include "mcp/payoff.hpp"
#include "mcp/pricer.hpp"
#include "mcp/stats.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {

constexpr std::string_view to_string(mcp::OptionType type)
{
    switch (type) {
    case mcp::OptionType::Call:
        return "Call";
    case mcp::OptionType::Put:
        return "Put";
    }
    throw std::logic_error("Unknown OptionType");
}

constexpr std::string_view to_string(mcp::VarianceReduction vr)
{
    switch (vr) {
    case mcp::VarianceReduction::None:
        return "None";
    case mcp::VarianceReduction::Antithetic:
        return "Antithetic";
    case mcp::VarianceReduction::ControlVariate:
        return "ControlVariate";
    case mcp::VarianceReduction::Both:
        return "Both";
    }
    throw std::logic_error("Unknown VarianceReduction");
}

} // namespace

int main(int argc, char* argv[])
{
    try {
        // [A0 & B0] Open both CSVs at the start of main so a bad path fails immediately
        const std::string csv_path = (argc > 1) ? argv[1] : "results/variance_reduction.csv";
        std::ofstream out(csv_path);
        if (!out) {
            std::cerr << "Error: cannot open " << csv_path << " for writing\n";
            return 1;
        }

        const std::string repeat_csv_path = (argc > 2) ? argv[2] : "results/variance_reduction_repeated.csv";
        std::ofstream repeat_out(repeat_csv_path);
        if (!repeat_out) {
            std::cerr << "Error: cannot open " << repeat_csv_path << " for writing\n";
            return 1;
        }

        out << "option_type,method,bs_price,mc_price,std_error,ci_low,ci_high,z_score,vrf,median_seconds,efficiency,num_samples,beta\n";
        out << std::setprecision(10);

        repeat_out << "option_type,method,num_runs,num_paths,rmse,mean_se,rmse_over_se,vrf_empirical,vrf_single_run\n";
        repeat_out << std::setprecision(10);

        constexpr double spot = 100.0;
        constexpr double strike = 100.0;
        constexpr double rate = 0.05;
        constexpr double dividend = 0.0;
        constexpr double volatility = 0.2;
        constexpr double maturity = 1.0;

        constexpr std::size_t num_paths = 1'000'000;
        constexpr std::uint64_t seed = 42;
        constexpr std::size_t num_timing_runs = 5;

        const mcp::Market market { spot, rate, dividend, volatility };
        const mcp::GBMPathGenerator gtor(market, maturity, 1);

        constexpr std::array<mcp::OptionType, 2> option_types = {
            mcp::OptionType::Call,
            mcp::OptionType::Put
        };

        constexpr std::array<mcp::VarianceReduction, 4> methods = {
            mcp::VarianceReduction::None,
            mcp::VarianceReduction::Antithetic,
            mcp::VarianceReduction::ControlVariate,
            mcp::VarianceReduction::Both
        };

        // Store Part A's single-run VRFs for side-by-side comparison in Part B
        std::array<std::array<double, methods.size()>, option_types.size()> single_run_vrf { };

        // -------------------------------------------------------------------------
        // Part A: Single-run benchmark with median timing across 5 runs
        // -------------------------------------------------------------------------
        std::cout << std::left
                  << std::setw(6) << "Type"
                  << std::setw(16) << "Method"
                  << std::right
                  << std::setw(10) << "BS"
                  << std::setw(10) << "MC"
                  << std::setw(11) << "SE"
                  << std::setw(9) << "z"
                  << std::setw(9) << "VRF"
                  << std::setw(11) << "seconds"
                  << std::setw(10) << "eff"
                  << std::setw(10) << "beta" << '\n';

        for (std::size_t opt_idx = 0; opt_idx < option_types.size(); ++opt_idx) {
            const mcp::OptionType option_type = option_types[opt_idx];
            const mcp::EuropeanOption option(strike, option_type);
            const double bs = mcp::option_price(market, strike, maturity, option_type);

            double se_plain = 0.0;
            double time_plain = 0.0;

            for (std::size_t meth_idx = 0; meth_idx < methods.size(); ++meth_idx) {
                const mcp::VarianceReduction method = methods[meth_idx];
                const mcp::MonteCarloPricer pricer(mcp::PricerConfig {
                    .num_paths = num_paths,
                    .seed = seed,
                    .vr = method });

                std::array<double, num_timing_runs> times { };
                mcp::MCResult mc_result { };
                for (std::size_t r = 0; r < num_timing_runs; ++r) {
                    const mcp::MCResult current = pricer.price(gtor, option);
                    times[r] = current.seconds;
                    if (r == 0) {
                        mc_result = current;
                    } else {
                        assert(current.price == mc_result.price);
                    }
                }

                std::ranges::sort(times);
                const double median_seconds = times[num_timing_runs / 2];

                if (method == mcp::VarianceReduction::None) {
                    se_plain = mc_result.std_error;
                    time_plain = median_seconds;
                }

                const double se_ratio = se_plain / mc_result.std_error;
                const double vrf = se_ratio * se_ratio;
                single_run_vrf[opt_idx][meth_idx] = vrf;

                const double efficiency = vrf * time_plain / median_seconds;
                const double z = (mc_result.price - bs) / mc_result.std_error;

                out << to_string(option_type) << ','
                    << to_string(method) << ','
                    << bs << ','
                    << mc_result.price << ','
                    << mc_result.std_error << ','
                    << mc_result.ci_low << ','
                    << mc_result.ci_high << ','
                    << z << ','
                    << vrf << ','
                    << median_seconds << ','
                    << efficiency << ','
                    << mc_result.num_samples << ','
                    << mc_result.beta << '\n';

                std::cout << std::left
                          << std::setw(6) << to_string(option_type)
                          << std::setw(16) << to_string(method)
                          << std::right << std::fixed
                          << std::setw(10) << std::setprecision(5) << bs
                          << std::setw(10) << std::setprecision(5) << mc_result.price
                          << std::setw(11) << std::setprecision(6) << mc_result.std_error
                          << std::setw(9) << std::setprecision(3) << z
                          << std::setw(9) << std::setprecision(2) << vrf
                          << std::setw(11) << std::setprecision(4) << median_seconds
                          << std::setw(10) << std::setprecision(2) << efficiency
                          << std::setw(10) << std::setprecision(4) << mc_result.beta << std::endl;
            }
            std::cout << '\n';
        }

        std::cout << "Wrote " << csv_path << '\n';

        // -------------------------------------------------------------------------
        // Part B: Repeated-run VRF and SE calibration check (common random numbers)
        // -------------------------------------------------------------------------
        constexpr std::size_t num_runs = 200;
        constexpr std::size_t repeat_paths = 100'000;
        constexpr std::uint64_t base_seed = 1000;

        std::cout << "\nRepeated-run check (" << num_runs << " runs x " << repeat_paths << " paths)\n";
        std::cout << std::left
                  << std::setw(6) << "Type"
                  << std::setw(16) << "Method"
                  << std::right
                  << std::setw(12) << "RMSE"
                  << std::setw(12) << "mean SE"
                  << std::setw(10) << "RMSE/SE"
                  << std::setw(11) << "VRF emp"
                  << std::setw(11) << "VRF 1-run" << '\n';

        for (std::size_t opt_idx = 0; opt_idx < option_types.size(); ++opt_idx) {
            const mcp::OptionType option_type = option_types[opt_idx];
            const mcp::EuropeanOption option(strike, option_type);
            const double bs = mcp::option_price(market, strike, maturity, option_type);

            double mse_plain = 0.0;

            for (std::size_t meth_idx = 0; meth_idx < methods.size(); ++meth_idx) {
                const mcp::VarianceReduction method = methods[meth_idx];

                double sum_sq_err = 0.0;
                mcp::RunningStats se_stats;

                for (std::size_t run = 0; run < num_runs; ++run) {
                    const mcp::MonteCarloPricer pricer(mcp::PricerConfig {
                        .num_paths = repeat_paths,
                        .seed = base_seed + run,
                        .vr = method });

                    const mcp::MCResult result = pricer.price(gtor, option);
                    const double err = result.price - bs;
                    sum_sq_err += err * err;
                    se_stats.update(result.std_error);
                }

                const double mse = sum_sq_err / static_cast<double>(num_runs);
                const double rmse = std::sqrt(mse);

                if (method == mcp::VarianceReduction::None) {
                    mse_plain = mse;
                }

                const double vrf_empirical = mse_plain / mse;
                const double mean_se = se_stats.mean();
                const double rmse_over_se = rmse / mean_se;
                const double vrf_single = single_run_vrf[opt_idx][meth_idx];
                repeat_out << to_string(option_type) << ','
                           << to_string(method) << ','
                           << num_runs << ','
                           << repeat_paths << ','
                           << rmse << ','
                           << mean_se << ','
                           << rmse_over_se << ','
                           << vrf_empirical << ','
                           << vrf_single << '\n';
                std::cout << std::left
                          << std::setw(6) << to_string(option_type)
                          << std::setw(16) << to_string(method)
                          << std::right << std::fixed
                          << std::setw(12) << std::setprecision(6) << rmse
                          << std::setw(12) << std::setprecision(6) << mean_se
                          << std::setw(10) << std::setprecision(3) << rmse_over_se
                          << std::setw(11) << std::setprecision(2) << vrf_empirical
                          << std::setw(11) << std::setprecision(2) << vrf_single << std::endl;
            }
            std::cout << '\n';
        }
        std::cout << "Wrote " << repeat_csv_path << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}