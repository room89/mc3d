#pragma once

#include <cfenv>
#include <charconv>
#include <concepts>
#include <iterator>
#include <locale>
#include <ostream>
#include <string>
#include <string_view>

namespace mc3d {
// Numeric diagnostic tables use defaultfloat with 17 significant digits.
// Flush before checking or closing the destination stream.
class BufferedCsv {
 public:
  explicit BufferedCsv(std::ostream& out)
      : out_(out), classic_(out.getloc() == std::locale::classic() &&
                            std::fegetround() == FE_TONEAREST) {
    out_.precision(17);
    buffer_.reserve(kChunkSize);
  }

  BufferedCsv& operator<<(char c) {
    buffer_.push_back(c);
    if (buffer_.size() >= kChunkSize) Flush();
    return *this;
  }

  BufferedCsv& operator<<(std::string_view text) {
    if (text.size() >= kChunkSize) {
      Flush();
      out_ << text;
    } else {
      buffer_.append(text);
      if (buffer_.size() >= kChunkSize) Flush();
    }
    return *this;
  }

  BufferedCsv& operator<<(bool value) { return *this << static_cast<int>(value); }

  template <class T> requires (std::integral<T> || std::floating_point<T>)
  BufferedCsv& operator<<(T value) {
    if (classic_) {
      char digits[64];
      std::to_chars_result result;
      if constexpr (std::floating_point<T>)
        result = std::to_chars(digits, std::end(digits), value, std::chars_format::general, 17);
      else
        result = std::to_chars(digits, std::end(digits), value);
      if (result.ec == std::errc{})
        return *this << std::string_view(digits, result.ptr);
    }
    Flush();
    out_ << value;
    return *this;
  }

  BufferedCsv& operator<<(const char* text) { return *this << std::string_view(text); }

  void Flush() {
    out_.write(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
    buffer_.clear();
  }

 private:
  static constexpr std::size_t kChunkSize = 256 * 1024;
  std::ostream& out_;
  bool classic_;
  std::string buffer_;
};
}  // namespace mc3d
