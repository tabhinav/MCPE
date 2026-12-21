#pragma once
#include <cmath>
#include <stdexcept>

namespace mcp {

    // Market parameters for the Black-Scholes model, 
    // S0: initial stock price, r: risk-free interest rate, q: dividend yield, sigma: volatility
    // Here r, q, and sigma are expressed as annualised decimal values (e.g., 0.05 for 5%).
struct Market {
        private:
            double stock_val_;
            double interest_rate_val_;
            double div_yield_val_;
            double sigma_val_;

        public:
            double stock_val() const {
                return stock_val_;
            };
            double interest_rate_val() const {
                return interest_rate_val_;
            };
            double div_yield_val() const {
                return div_yield_val_;
            };
            double sigma_val() const {
                return sigma_val_;
            };

            Market(double stock_val, double interest_rate_val, double div_yield_val, double sigma_val)
                : stock_val_(stock_val), interest_rate_val_(interest_rate_val), div_yield_val_(div_yield_val), sigma_val_(sigma_val) {
            // Check all four are finite with std::isfinite to account for NaN and infinity values
            if (!std::isfinite(stock_val) || !std::isfinite(interest_rate_val) || !std::isfinite(div_yield_val) || !std::isfinite(sigma_val)) {
                throw std::invalid_argument("All market parameters must be finite.");
            }
            if (sigma_val < 0.0 || stock_val <= 0.0) {
                throw std::invalid_argument("Stock price must be positive and volatility must be non-negative.");
            }

        }
    };
}