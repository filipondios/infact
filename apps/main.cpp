// T1.6 owns this file. Skeleton of the final flow; every library call is still a stub.
#include <chrono>
#include <exception>
#include <iostream>

#include "lenstra/cli.hpp"
#include "lenstra/factor.hpp"
#include "lenstra/format.hpp"
#include "lenstra/rng.hpp"

int main(int argc, char** argv) {
  try {
    auto parsed = lenstra::parse_args(argc, argv, std::cout, std::cerr);
    if (!parsed.args) return parsed.exit_code;
    const lenstra::Args& args = *parsed.args;

    lenstra::Rng rng = args.seed ? lenstra::Rng(*args.seed) : lenstra::Rng();
    const auto result = lenstra::factorize(args.number, args.options, rng, std::cerr);
    std::cout << lenstra::format_result(args.number, result.primes, args.base) << '\n';
    return result.complete() ? 0 : 1;
  } catch (const std::exception& e) {
    std::cerr << "lenstra: internal error: " << e.what() << '\n';
    return 70;
  }
}
