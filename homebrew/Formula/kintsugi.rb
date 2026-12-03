# TEMPLATE — the release workflow substitutes the version and checksum
# placeholders and pushes the result to broadinstitute/homebrew-kintsugi when
# the HOMEBREW_TAP_TOKEN secret is set; without it, the tap is updated by hand
# with the same substitution. Edit this copy, not the one in the tap.

class Kintsugi < Formula
  desc "Detect gene fusions from BAM/CRAM using gene-unique k-mers"
  homepage "https://github.com/broadinstitute/kintsugi"
  version "FORMULA_VERSION"

  on_macos do
    on_arm do
      url "https://github.com/broadinstitute/kintsugi/releases/download/vFORMULA_VERSION/kintsugi-macos-arm64.tar.gz"
      sha256 "SHA256_MACOS_ARM64"
    end
  end

  depends_on "htslib"

  def install
    bin.install "kintsugi"
  end

  test do
    assert_match version.to_s, shell_output("#{bin}/kintsugi --version")
  end
end
