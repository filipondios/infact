// T1.6 Flujo de la CLI. Los logs verbose van a stderr; stdout queda limpio.
#include <exception>
#include <iostream>
#include <string>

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

    if (!result.complete()) {
      const std::string message = lenstra::format_failure(args.number, args.options, args.base);
      std::cout << (args.json ? lenstra::json_failure(args.number, message) : message) << '\n';
      return 1;
    }
    if (args.json) {
      std::cout << lenstra::json_success(args.number, result.primes, args.options) << '\n';
    } else {
      std::cout << lenstra::format_result(args.number, result.primes, args.base) << '\n';
    }
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "lenstra: internal error: " << e.what() << '\n';
    return 70;
  }
}
