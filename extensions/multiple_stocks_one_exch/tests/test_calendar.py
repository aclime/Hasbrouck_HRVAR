"""Day selection with the spec's default config and events.csv."""
from datetime import date

from hrvar.calendar import select_days
from hrvar.config import load_config


def test_default_days_match_spec():
    cfg = load_config()
    t, notes = select_days(cfg)
    used = list(t.loc[t["status"] == "used", "date"])
    assert used == [date(2026, 9, d) for d in (17, 18, 21, 22, 23, 24, 25, 28, 29)] + [date(2026, 10, 1)]
    assert not notes                                       # no extension needed
    row = t.set_index("date")
    assert row.loc[date(2026, 9, 18), "is_flagged"]        # quad witching
    assert row.loc[date(2026, 9, 30), "status"] == "dropped"
    assert row.loc[date(2026, 10, 1), "n_masks"] == 1      # two 10:00 releases merge into one mask


def test_halt_drop_extends_range_past_drop_days():
    cfg = load_config()
    t, notes = select_days(cfg, {date(2026, 9, 22): "halt: test"})
    used = list(t.loc[t["status"] == "used", "date"])
    assert len(used) == 10 and date(2026, 9, 22) not in used
    # Oct 2 is a drop_day (Employment Situation), so the extension skips to Oct 5
    assert used[-1] == date(2026, 10, 5) and notes
