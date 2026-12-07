#include "file_sha256.h"

#include <array>
#include <fstream>
#include <memory>
#include <stdexcept>

#include "../third_party/picosha2.h"

#if defined(MC3D_COMMONCRYPTO_SHA256)
#include <CommonCrypto/CommonDigest.h>
#elif defined(MC3D_OPENSSL_SHA256)
#include <openssl/evp.h>
#endif

namespace mc3d {
std::string FileSha256(const std::filesystem::path& path) {
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("Cannot hash " + path.string());

  auto read_chunks = [&](auto update) {
    std::array<unsigned char, 65536> buffer;
    while (input.read(reinterpret_cast<char*>(buffer.data()), buffer.size()) || input.gcount())
      update(buffer.data(), static_cast<std::size_t>(input.gcount()));
    if (input.bad() || !input.eof()) throw std::runtime_error("Cannot read " + path.string());
  };
#if defined(MC3D_COMMONCRYPTO_SHA256)
  CC_SHA256_CTX context;
  CC_SHA256_Init(&context);
  read_chunks([&](const unsigned char* data, std::size_t size) {
    CC_SHA256_Update(&context, data, static_cast<CC_LONG>(size));
  });
  std::array<unsigned char, CC_SHA256_DIGEST_LENGTH> digest;
  CC_SHA256_Final(digest.data(), &context);
  return picosha2::bytes_to_hex_string(digest.begin(), digest.end());
#elif defined(MC3D_OPENSSL_SHA256)
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(EVP_MD_CTX_new(), EVP_MD_CTX_free);
  auto require_success = [&](int result) {
    if (result != 1) throw std::runtime_error("Cannot hash " + path.string());
  };
  if (!context) throw std::runtime_error("Cannot initialize SHA-256 for " + path.string());
  require_success(EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr));
  read_chunks([&](const unsigned char* data, std::size_t size) {
    require_success(EVP_DigestUpdate(context.get(), data, size));
  });
  std::array<unsigned char, 32> digest;
  require_success(EVP_DigestFinal_ex(context.get(), digest.data(), nullptr));
  return picosha2::bytes_to_hex_string(digest.begin(), digest.end());
#else
  picosha2::hash256_one_by_one hasher;
  read_chunks([&](const unsigned char* data, std::size_t size) { hasher.process(data, data + size); });
  hasher.finish();
  return picosha2::get_hash_hex_string(hasher);
#endif
}
}
