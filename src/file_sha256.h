#pragma once

#include <filesystem>
#include <string>

namespace mc3d {
std::string FileSha256(const std::filesystem::path& path);
}
