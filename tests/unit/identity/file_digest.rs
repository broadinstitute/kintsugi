//! Tests for `src/file_digest.rs`: SHA-256 of whole files and the input digest thread.

use crate::file_digest::{sha256_file, InputDigest};

const EMPTY_SHA256: &str = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";
const ABC_SHA256: &str = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";

#[test]
fn an_empty_file_has_zero_bytes_and_the_empty_message_digest() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("empty");
    std::fs::write(&p, b"").unwrap();
    let d = sha256_file(&p).unwrap();
    assert_eq!(d.bytes, 0);
    assert_eq!(d.sha256, EMPTY_SHA256);
}

#[test]
fn the_digest_records_the_path_as_given() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("abc.txt");
    std::fs::write(&p, b"abc").unwrap();
    let d = sha256_file(&p).unwrap();
    assert_eq!(d.path, p.display().to_string());
    assert_eq!(d.bytes, 3);
    assert_eq!(d.sha256, ABC_SHA256);
}

#[test]
fn a_directory_cannot_be_digested() {
    let dir = tempfile::tempdir().unwrap();
    let e = format!("{:#}", sha256_file(dir.path()).unwrap_err());
    assert!(e.contains("to digest it"), "{e}");
}

#[test]
fn input_digest_returns_one_digest_per_path_in_order() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a");
    let b = dir.path().join("b");
    std::fs::write(&a, b"abc").unwrap();
    std::fs::write(&b, b"").unwrap();
    let got = InputDigest::spawn(vec![b.clone(), a.clone()])
        .join()
        .unwrap();
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].sha256, EMPTY_SHA256);
    assert_eq!(got[0].path, b.display().to_string());
    assert_eq!(got[1].sha256, ABC_SHA256);
    assert_eq!(got[1].bytes, 3);
}

#[test]
fn input_digest_of_no_paths_is_empty() {
    assert!(InputDigest::spawn(Vec::new()).join().unwrap().is_empty());
}

#[test]
fn input_digest_fails_when_any_input_is_missing() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a");
    std::fs::write(&a, b"abc").unwrap();
    let e = format!(
        "{:#}",
        InputDigest::spawn(vec![a, dir.path().join("gone")])
            .join()
            .unwrap_err()
    );
    assert!(e.contains("gone"), "{e}");
}

#[test]
fn a_file_digest_serializes_with_its_three_fields() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("abc.txt");
    std::fs::write(&p, b"abc").unwrap();
    let v = serde_json::to_value(sha256_file(&p).unwrap()).unwrap();
    assert_eq!(v["bytes"], 3);
    assert_eq!(v["sha256"], ABC_SHA256);
    assert!(v["path"].is_string());
}
