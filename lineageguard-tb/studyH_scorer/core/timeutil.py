from __future__ import annotations

from datetime import datetime, timedelta, timezone

IST = timezone(timedelta(hours=5, minutes=30))


def now_stamps() -> dict[str, str]:
    utc = datetime.now(timezone.utc)
    ist = utc.astimezone(IST)
    return {"utc": utc.isoformat(), "ist": ist.isoformat()}
