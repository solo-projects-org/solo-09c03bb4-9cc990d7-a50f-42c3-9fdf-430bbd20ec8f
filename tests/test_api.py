"""接口测试: HTTP 层行为与输入校验。"""
from fastapi.testclient import TestClient

from app.main import app

client = TestClient(app)


def _valid_body():
    return {
        "downcast": {
            "pressure": [
                {"t": 0, "pressure": 0},
                {"t": 1, "pressure": 50},
                {"t": 2, "pressure": 100},
            ],
            "temperature": [
                {"t": 0, "temperature": 20.0},
                {"t": 1, "temperature": 17.5},
                {"t": 2, "temperature": 15.0},
            ],
        },
        "upcast": {
            "pressure": [
                {"t": 10, "pressure": 100},
                {"t": 11, "pressure": 50},
                {"t": 12, "pressure": 0},
            ],
            "temperature": [
                {"t": 10, "temperature": 15.5},
                {"t": 11, "temperature": 18.0},
                {"t": 12, "temperature": 20.5},
            ],
        },
        "pressures": [50, 100, 300],
        "temp_lag_seconds": 1.0,
        "max_interp_gap_seconds": 2.0,
    }


def test_health():
    resp = client.get("/health")
    assert resp.status_code == 200
    assert resp.json() == {"status": "ok"}


def test_recheck_ok():
    resp = client.post("/api/v1/ctd/recheck", json=_valid_body())
    assert resp.status_code == 200
    data = resp.json()
    assert data["result_count"] == 3
    by_pressure = {r["pressure"]: r for r in data["results"]}

    r50 = by_pressure[50]
    assert r50["status"] == "ok"
    # 下放 t=1 经过 50, 查 t=2 -> 15.0; 回收 t=11 经过, 查 t=12 -> 20.5
    assert r50["delta_temperature"] == 20.5 - 15.0
    assert r50["downcast"]["crossing"]["kind"] == "exact"

    r100 = by_pressure[100]
    # 下放段 t=2 恰好命中 100, 查询时刻 2+1=3 超出温度记录范围 [0,2] -> 缺温
    assert r100["status"] == "no_delta"
    assert r100["downcast"]["crossing_count"] == 1  # 缺温也照算经过次数
    assert "不外推" in r100["reason"]

    r300 = by_pressure[300]
    assert r300["status"] == "no_delta"
    assert "未经过" in r300["reason"]


def test_recheck_422_on_empty_pressures():
    body = _valid_body()
    body["pressures"] = []
    resp = client.post("/api/v1/ctd/recheck", json=body)
    assert resp.status_code == 422


def test_recheck_422_on_negative_lag():
    body = _valid_body()
    body["temp_lag_seconds"] = -1
    resp = client.post("/api/v1/ctd/recheck", json=body)
    assert resp.status_code == 422


def test_recheck_422_on_zero_max_gap():
    body = _valid_body()
    body["max_interp_gap_seconds"] = 0
    resp = client.post("/api/v1/ctd/recheck", json=body)
    assert resp.status_code == 422


def test_recheck_422_on_non_increasing_time():
    body = _valid_body()
    body["downcast"]["pressure"] = [
        {"t": 0, "pressure": 0},
        {"t": 0, "pressure": 50},
    ]
    resp = client.post("/api/v1/ctd/recheck", json=body)
    assert resp.status_code == 422
    assert "严格递增" in resp.json()["detail"]


def test_recheck_oscillation_truncation_end_to_end():
    # 下放段 60 个来回折返: 50 dbar 被经过 120 次, 时刻截断到最早 50 个;
    # 回收段只经过一次, 仍独立给出明细; 该档因下放段多次经过不给温差。
    body = _valid_body()
    down_pressure = [
        {"t": t, "pressure": 0 if t % 2 == 0 else 100}
        for t in range(121)
    ]
    body["downcast"]["pressure"] = down_pressure
    body["downcast"]["temperature"] = [
        {"t": t, "temperature": 20.0 - 0.1 * t} for t in range(121)
    ]
    body["pressures"] = [50]
    resp = client.post("/api/v1/ctd/recheck", json=body)
    assert resp.status_code == 200
    (res,) = resp.json()["results"]
    down = res["downcast"]
    assert res["status"] == "no_delta"
    assert down["crossing_count"] == 120
    assert down["crossing_times_truncated"] is True
    assert len(down["crossing_times"]) == 50
    assert down["crossing_times"][0] == 0.5
    assert down["crossing_times"][-1] == 49.5
    assert down["crossing"] is None  # 多次经过不给单次明细(序列化为 null)
    assert res["upcast"]["crossing_count"] == 1


def test_recheck_422_on_nan_target():
    resp = client.post(
        "/api/v1/ctd/recheck",
        content=b'{"downcast": {"pressure": [], "temperature": []},'
        b'"upcast": {"pressure": [], "temperature": []},'
        b'"pressures": [NaN], "temp_lag_seconds": 1, "max_interp_gap_seconds": 2}',
        headers={"content-type": "application/json"},
    )
    assert resp.status_code == 422
