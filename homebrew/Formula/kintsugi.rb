# TEMPLATE — the release workflow substitutes the version and checksum
# placeholders, then pushes the result to broadinstitute/homebrew-kintsugi.
# Do not edit the copy in the tap by hand; edit this one.

# broadinstitute/kintsugi is PRIVATE while the manuscript is in preparation, so
# release assets cannot be fetched anonymously. This strategy downloads them
# through the GitHub API instead, authenticating with HOMEBREW_GITHUB_API_TOKEN
# (a personal access token with read access to the repository). It works
# unchanged once the repository is public — the token then just stops being
# required for access (it still helps with API rate limits).
class GitHubPrivateRepositoryReleaseDownloadStrategy < CurlDownloadStrategy
  def initialize(url, name, version, **meta)
    super
    match = url.match(%r{https://github\.com/([^/]+)/([^/]+)/releases/download/([^/]+)/(\S+)})
    raise CurlDownloadStrategyError, "Invalid GitHub release URL: #{url}" unless match

    _, @owner, @repo, @tag, @filename = *match
    @github_token = ENV["HOMEBREW_GITHUB_API_TOKEN"]
    return if @github_token

    raise CurlDownloadStrategyError,
          "HOMEBREW_GITHUB_API_TOKEN is required to install kintsugi while its " \
          "repository is private. Create a token with read access to " \
          "broadinstitute/kintsugi and export HOMEBREW_GITHUB_API_TOKEN=<token>."
  end

  private

  def _fetch(url:, resolved_url:, timeout:)
    curl_download "https://api.github.com/repos/#{@owner}/#{@repo}/releases/assets/#{asset_id}",
                  "--header", "Accept: application/octet-stream",
                  "--header", "Authorization: token #{@github_token}",
                  to: temporary_path, timeout: timeout
  end

  def asset_id
    @asset_id ||= begin
      release = GitHub::API.open_rest(
        "#{GitHub::API_URL}/repos/#{@owner}/#{@repo}/releases/tags/#{@tag}",
      )
      asset = release["assets"].find { |a| a["name"] == @filename }
      raise CurlDownloadStrategyError, "Asset #{@filename} not found on release #{@tag}." unless asset

      asset["id"]
    end
  end
end

class Kintsugi < Formula
  desc "Detect gene fusions from BAM/CRAM using gene-unique k-mers"
  homepage "https://github.com/broadinstitute/kintsugi"
  version "FORMULA_VERSION"

  on_macos do
    on_arm do
      url "https://github.com/broadinstitute/kintsugi/releases/download/vFORMULA_VERSION/kintsugi-macos-arm64.tar.gz",
          using: GitHubPrivateRepositoryReleaseDownloadStrategy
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
