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
#include <string_view>

namespace {

void print_comparison(std::string_view label, double bs, const mcp::MCResult& mc) {
    const double diff = mc.price - bs;
    const double se_err = mc.std_error > 0.0 ? diff / mc.std_error : 0.0;
    const bool in_ci = (mc.ci_low <= bs) && (bs <= mc.ci_high);

    std::cout << std::fixed << std::setprecision(6)
              << label << ":\n"
              << "  Black-Scholes  : " << bs << '\n'
              << "  Monte Carlo    : " << mc.price << " +/- " << mc.std_error
              << "  (95% CI: [" << mc.ci_low << ", " << mc.ci_high << "])\n"
              << "  CI contains BS : " << (in_ci ? "yes" : "no") << '\n'
              << "  MC - BS        : " << std::showpos << diff
              << "  (" << std::setprecision(2) << se_err << std::noshowpos << " SE)\n"
              << "  Elapsed        : " << std::setprecision(4) << mc.seconds << " s\n\n";
}

}  // namespace

int main() {
    try {
        constexpr double spot = 100.0;
        constexpr double strike = 100.0;
        constexpr double rate = 0.05;
        constexpr double dividend = 0.0;
        constexpr double volatility = 0.2;
        constexpr double maturity = 1.0;
        constexpr std::size_t num_steps = 1;
        constexpr std::size_t num_paths = 1'000'000;
        constexpr std::uint64_t seed = 42;

        const mcp::Market market{spot, rate, dividend, volatility};
        const mcp::GBMPathGenerator gtor(market, maturity, num_steps);
        const mcp::MonteCarloPricer pricer(mcp::PricerConfig{
            .num_paths = num_paths,
            .seed = seed,
        });

        const mcp::EuropeanOption call(strike, mcp::OptionType::Call);
        const mcp::EuropeanOption put(strike, mcp::OptionType::Put);

        const double bs_call = mcp::option_price(market, strike, maturity, mcp::OptionType::Call);
        const double bs_put = mcp::option_price(market, strike, maturity, mcp::OptionType::Put);

        const mcp::MCResult mc_call = pricer.price(gtor, call);
        const mcp::MCResult mc_put = pricer.price(gtor, put);

        std::cout << "European Option Pricing (Monte Carlo vs. Black-Scholes)\n"
                  << "-------------------------------------------------------\n"
                  << std::fixed << std::setprecision(2)
                  << "S0 = " << spot << ", K = " << strike
                  << ", r = " << rate << ", q = " << dividend
                  << ", sigma = " << volatility << ", T = " << maturity << "y\n"
                  << "Paths = " << num_paths << ", Steps = " << num_steps
                  << ", Seed = " << seed << "\n\n";

        print_comparison("European Call", bs_call, mc_call);
        print_comparison("European Put", bs_put, mc_put);

        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
