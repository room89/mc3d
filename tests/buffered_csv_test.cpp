#include "buffered_csv.h"

#include <gtest/gtest.h>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

TEST(BufferedCsvTest, MatchesStreamIncludingExtendedPrecisionAndChunkBoundaries) {
  std::ostringstream expected, actual;
  expected << std::setprecision(17);
  mc3d::BufferedCsv csv(actual);
  auto rows = [](auto& out) {
    for (int i = 0; i < 4000; ++i) {
      out << i << ';' << true << ';' << -0.0 << ';' << 1e-12 << ';'
          << std::nextafter(1.0L, 2.0L) << ';'
          << std::numeric_limits<long double>::max() << ';'
          << std::numeric_limits<long double>::min() << ";;valid\n";
    }
  };
  rows(expected);
  rows(csv);
  csv.Flush();
  EXPECT_EQ(actual.str(), expected.str());
}
