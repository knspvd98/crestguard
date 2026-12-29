"""Tests for archived Stage 14 short-lead (lead=7d) SBAS pilot integrity and metrics."""

from pathlib import Path
import pandas as pd
import pytest

ARCHIVED = Path(__file__).resolve().parents[1] / "results" / "stage14_transients_lead7"


def test_scene_and_checkpoint_audits_have_zero_future_leaks():
    scene_df = pd.read_csv(ARCHIVED / "lead7_scene_audit.csv")
    ckpt_df = pd.read_csv(ARCHIVED / "lead7_checkpoint_audit.csv")

    assert len(scene_df) == 28
    assert len(ckpt_df) == 28
    assert (scene_df["future_leak"] == 0).all()
    assert (ckpt_df["future_leak"] == 0).all()
    assert (ckpt_df["status"] == "ok").all()
    assert int(scene_df["n_new_in_gap"].sum()) == 54


def test_archived_lead7_key_auc_numbers():
    auc_df = pd.read_csv(ARCHIVED / "lead7_auc_comparison.csv").set_index(
        ["lead", "panel", "method"]
    )
    assert auc_df.loc[(7, "all_7_failures", "hinge"), "auc"] == pytest.approx(0.6395, abs=1e-4)
    assert auc_df.loc[(7, "all_7_failures", "M4"), "auc"] == pytest.approx(0.7619, abs=1e-4)
    assert auc_df.loc[(30, "all_7_failures", "hinge"), "auc"] == pytest.approx(0.4898, abs=1e-4)
    assert auc_df.loc[(30, "all_7_failures", "M4"), "auc"] == pytest.approx(0.8095, abs=1e-4)

    assert auc_df.loc[(30, "excl_2018_09_16_florence_4", "hinge"), "auc"] == pytest.approx(
        0.6667, abs=1e-4
    )
    assert auc_df.loc[(7, "excl_2018_09_16_florence_4", "hinge"), "auc"] == pytest.approx(
        0.5833, abs=1e-4
    )
