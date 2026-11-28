#include "lenstra/format.hpp"

#include <iomanip>
#include <sstream>
#include <string>

namespace lenstra {
namespace {

std::string json_quote(const std::string &s) {
  std::string out = "\"";
  for (unsigned char c : s) {
    switch (c) {
    case '"':
      out += "\\\"";
      break;
    case '\\':
      out += "\\\\";
      break;
    case '\n':
      out += "\\n";
      break;
    case '\r':
      out += "\\r";
      break;
    case '\t':
      out += "\\t";
      break;
    default:
      if (c < 0x20) {
        std::ostringstream esc;
        esc << "\\u" << std::hex << std::setw(4) << std::setfill('0') << static_cast<int>(c);
        out += esc.str();
      } else {
        out += static_cast<char>(c);
      }
    }
  }
  out += '"';
  return out;
}

bool is_prime_result(const Factors &factors) {
  return factors.size() == 1 && factors.begin()->second == 1;
}

} // namespace

std::string format_number(const mpz_class &n, Base base) {
  switch (base) {
  case Base::Bin:
    return "0b" + n.get_str(2);
  case Base::Oct:
    return "0o" + n.get_str(8);
  case Base::Hex:
    return "0x" + n.get_str(16);
  case Base::Dec:
    return n.get_str(10);
  }
  return n.get_str(10);
}

std::string format_result(const mpz_class &n, const Factors &factors, Base base) {
  if (is_prime_result(factors))
    return format_number(n, base) + " is prime (Miller-Rabin).";
  std::string out = format_number(n, base) + " = ";
  bool first = true;
  for (const auto &[p, e] : factors) {
    if (!first)
      out += " * ";
    first = false;
    out += format_number(p, base);
    if (e > 1)
      out += "^" + std::to_string(e);
  }
  return out + "  (composite, verified with Miller-Rabin)";
}

std::string format_failure(const mpz_class &n, const Result &result, const Options &options,
                           Base base) {
  const std::string suggestion = " with b1=" + std::to_string(options.b1) + " and " +
                                 std::to_string(options.curves) + " curves. Try larger values.";
  if (result.primes.empty())
    return "Could not factorize " + format_number(n, base) + suggestion;

  std::string out = format_number(n, base) + " = ";
  bool first = true;
  for (const auto &[p, e] : result.primes) {
    if (!first)
      out += " * ";
    first = false;
    out += format_number(p, base);
    if (e > 1)
      out += "^" + std::to_string(e);
  }
  for (const auto &composite : result.unfactored) {
    if (!first)
      out += " * ";
    first = false;
    out += "[C" + std::to_string(composite.get_str().size()) + "]";
  }
  return out + "  (incomplete: unfactored composite " + result.unfactored.front().get_str() + ")" +
         suggestion;
}

std::string json_success(const mpz_class &n, const Factors &factors, const Options &options,
                         const std::map<mpz_class, FactorBounds> &bounds) {
  std::ostringstream out;
  out << "{\"number\": " << n.get_str()
      << ", \"prime\": " << (is_prime_result(factors) ? "true" : "false") << ", \"factors\": {";
  bool first = true;
  for (const auto &[p, e] : factors) {
    if (!first)
      out << ", ";
    first = false;
    out << json_quote(p.get_str()) << ": " << e;
  }
  out << "}, \"b1\": " << options.b1 << ", \"curves\": " << options.curves;
  if (!bounds.empty()) {
    out << ", \"factor_bounds\": {";
    bool first_bound = true;
    for (const auto &[p, pair] : bounds) {
      if (!first_bound)
        out << ", ";
      first_bound = false;
      out << json_quote(p.get_str()) << ": [" << pair.first << ", " << pair.second << "]";
    }
    out << "}";
  }
  out << "}";
  return out.str();
}

std::string json_failure(const mpz_class &n, const std::string &error, const Result &result) {
  std::string out =
      "{\"number\": " + n.get_str() + ", \"factored\": false, \"error\": " + json_quote(error);
  if (!result.primes.empty()) {
    out += ", \"factors\": {";
    bool first = true;
    for (const auto &[p, e] : result.primes) {
      if (!first)
        out += ", ";
      first = false;
      out += json_quote(p.get_str()) + ": " + std::to_string(e);
    }
    out += "}, \"unfactored\": [";
    first = true;
    for (const auto &composite : result.unfactored) {
      if (!first)
        out += ", ";
      first = false;
      out += json_quote(composite.get_str());
    }
    out += "]";
  }
  return out + "}";
}

} // namespace lenstra
