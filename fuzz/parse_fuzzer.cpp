#include "lenstra/cli.hpp"
#include <cstddef>
#include <cstdint>
#include <sstream>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *data,
                                      std::size_t size) {
  const std::string text(reinterpret_cast<const char *>(data), size);
  for (lenstra::Base base : {lenstra::Base::Bin, lenstra::Base::Oct,
                             lenstra::Base::Dec, lenstra::Base::Hex})
    (void)lenstra::parse_integer(text, base);

  if (!text.empty() && text.find('\0') == std::string::npos) {
    std::ostringstream out, err;
    const char *argv[] = {"lenstra", "-n", text.c_str()};
    (void)lenstra::parse_args(3, argv, out, err);
  }
  return 0;
}
