#include "include/fast_greeks.hpp"
#include <iostream>

int main() {
    using namespace fast_greeks;
    
    double price = bsm::price_call(100.0, 100.0, 1.0, 0.05, 0.20);
    std::cout << "Call price: " << price << "\n";
    
    return 0;
}