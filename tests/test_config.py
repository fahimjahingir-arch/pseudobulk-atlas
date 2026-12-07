from pbatlas.config import load_config


def test_only_paths_are_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv("PBATLAS_TEST_ROOT", "/data/root")
    cfg_file = tmp_path / "c.yaml"
    cfg_file.write_text(
        "paths:\n  raw: ${PBATLAS_TEST_ROOT}/raw\n"
        "design: \"~donor + condition\"\n"
        "note: ${PBATLAS_TEST_ROOT}\n",
        encoding="utf-8",
    )
    cfg = load_config(cfg_file)
    assert cfg["paths"]["raw"] == "/data/root/raw"
    assert cfg["design"] == "~donor + condition"
    assert cfg["note"] == "${PBATLAS_TEST_ROOT}"
