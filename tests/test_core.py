"""核心算法测试: 经过判定、恒压停留、温度取值、批量一致性与截断。"""
import random

import pytest

from app.core import (
    KIND_DWELL,
    KIND_EXACT,
    KIND_LINEAR,
    MAX_LISTED_CROSSING_TIMES,
    SegmentSeries,
    find_crossings_batch,
    interpolate_temperature,
    recheck_job,
)


# ---------- find_crossings_batch ----------


def test_linear_crossing_interpolates_time():
    events = find_crossings_batch([0, 1, 2, 3], [0, 10, 20, 30], [15])
    tc = events[15]
    assert tc.count == 1
    assert len(tc.times) == 1
    c = tc.first_crossing
    assert c.kind == KIND_LINEAR
    assert c.time == pytest.approx(1.5)
    assert c.points == ((1, 10), (2, 20))


def test_exact_hit_counts_only_once():
    # 采样点恰好等于目标压力: 相邻两个区间共享该点, 只算一次
    tc = find_crossings_batch([0, 1, 2], [98, 100, 102], [100])[100]
    assert tc.count == 1
    c = tc.first_crossing
    assert c.kind == KIND_EXACT
    assert c.time == 1
    assert c.points == ((1, 100),)


def test_dwell_counts_multiple():
    # 恒压停留: 连续 3 个采样点等于目标压力 -> 3 次经过
    tc = find_crossings_batch(
        [0, 1, 2, 3, 4], [98, 100, 100, 100, 102], [100]
    )[100]
    assert tc.count == 3
    assert tc.has_dwell is True
    assert tc.times == [1, 2, 3]
    # 多次经过不保留单次明细
    assert tc.first_crossing is None


def test_no_crossing_when_target_out_of_range():
    events = find_crossings_batch([0, 1, 2], [10, 20, 30], [5, 35])
    assert events[5].count == 0 and events[5].times == []
    assert events[35].count == 0 and events[35].times == []


def test_oscillation_counts_each_pass():
    tc = find_crossings_batch(
        [0, 1, 2, 3, 4], [0, 10, 0, 10, 0], [5]
    )[5]
    assert tc.count == 4
    assert tc.times == [0.5, 1.5, 2.5, 3.5]
    assert tc.has_dwell is False


def test_exact_hit_at_series_boundary():
    tc = find_crossings_batch([0, 1, 2], [100, 90, 80], [100])[100]
    assert tc.count == 1
    assert tc.first_crossing.kind == KIND_EXACT
    assert tc.first_crossing.time == 0


def test_dwell_marker_survives_truncation():
    # 超过 50 个采样点的恒压停留: 时刻被截断, 恒压标记仍覆盖整段
    n = MAX_LISTED_CROSSING_TIMES + 20
    times = list(range(n + 2))
    pressures = [0.0] + [42.0] * n + [100.0]
    tc = find_crossings_batch(times, pressures, [42])[42]
    assert tc.count == n
    assert len(tc.times) == MAX_LISTED_CROSSING_TIMES
    assert tc.has_dwell is True
    assert tc.first_crossing is None


def test_truncation_keeps_earliest_times():
    # 折返 60 个来回, 目标 50 被经过 120 次: 只留最早 50 个时刻
    times = list(range(121))
    pressures = [0 if k % 2 == 0 else 100 for k in range(121)]
    tc = find_crossings_batch(times, pressures, [50])[50]
    assert tc.count == 120
    assert len(tc.times) == MAX_LISTED_CROSSING_TIMES
    # 最早的 50 个经过时刻: 0.5, 1.5, ..., 49.5
    assert tc.times == pytest.approx([k + 0.5 for k in range(50)])
    assert tc.first_crossing is None  # 多次经过不留明细


def test_wide_interval_counts_all_bins_without_storing_them():
    # 一个相邻区间跨过 2000 个待核档: 次数照计, 每档只存 1 个时刻
    targets = [k + 0.5 for k in range(2000)]
    events = find_crossings_batch([0, 10], [0, 2000], targets)
    for t in targets:
        tc = events[t]
        assert tc.count == 1
        assert len(tc.times) == 1
        assert tc.first_crossing is not None
        assert tc.first_crossing.kind == KIND_LINEAR
    # 区间外的档不计
    outside = find_crossings_batch([0, 10], [0, 2000], [-5, 2005])
    assert outside[-5].count == 0 and outside[2005].count == 0


def test_wide_interval_after_list_full_still_counts():
    # 折返把档 50 的时刻列满(121 次, 只存最早 50 个)后, 末尾再追加一个
    # 只跨过带外档 150 的大区间: 150 仅被该大区间跨过一次
    times = list(range(122))
    # 122 个点: 0..121, 末点压力 100; 共 121 个区间, 全部跨过 50
    pressures = [0 if k % 2 == 0 else 100 for k in range(122)]
    # 追加的 100 与尾部 100 合并为恒值游程; 大区间 100->200 不跨过 50
    times += [122, 123]
    pressures += [100, 200]
    events = find_crossings_batch(times, pressures, [50, 150])
    tc50 = events[50]
    assert tc50.count == 121
    assert len(tc50.times) == 50      # 列满后后续经过不再逐档存放
    assert tc50.times[-1] == pytest.approx(49.5)
    tc150 = events[150]
    assert tc150.count == 1           # 只被末尾大区间跨过一次
    assert len(tc150.times) == 1
    assert tc150.first_crossing.kind == KIND_LINEAR


def _naive_crossing_times(times, pressures, target):
    """逐压力重扫的朴素实现, 用于交叉验证批量实现。"""
    out = []
    n = len(times)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and pressures[j + 1] == pressures[i]:
            j += 1
        if pressures[i] == target:
            out.extend(times[k] for k in range(i, j + 1))
        i = j + 1
    for i in range(n - 1):
        p0, p1 = pressures[i], pressures[i + 1]
        if (p0 - target) * (p1 - target) < 0:
            out.append(times[i] + (target - p0) / (p1 - p0) * (times[i + 1] - times[i]))
    return sorted(out)


def test_batch_matches_naive_per_target_scan():
    rng = random.Random(20261126)
    for _ in range(50):
        n = rng.randint(2, 60)
        times = sorted(rng.sample(range(1000), n))
        # 小取值集合制造精确命中与恒压停留
        pressures = [rng.choice([0, 10, 20, 30, 40, 50, 50, 50]) for _ in range(n)]
        targets = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60]
        batch = find_crossings_batch(times, pressures, targets)
        for target in targets:
            expected = _naive_crossing_times(times, pressures, target)
            tc = batch[target]
            assert tc.count == len(expected), (times, pressures, target)
            # 朴素实现给全量时刻, 批量实现只保证最早 50 个
            assert tc.times == pytest.approx(expected[:MAX_LISTED_CROSSING_TIMES])
            # 恒压标记与朴素结果一致(目标值上出现过连续重复点)
            expect_dwell = any(
                pressures[i] == target and pressures[i] == pressures[i + 1]
                for i in range(n - 1)
            )
            assert tc.has_dwell == expect_dwell


def test_batch_truncated_case_matches_naive_counts():
    # 大规模折返 + 上千待核档: 与朴素实现逐档对拍次数和最早时刻
    rng = random.Random(20261127)
    n = 300
    times = list(range(n))
    pressures = [rng.choice([0, 25, 50, 75, 100]) for _ in range(n)]
    targets = list(range(0, 101))
    batch = find_crossings_batch(times, pressures, targets)
    for target in targets:
        expected = _naive_crossing_times(times, pressures, target)
        tc = batch[target]
        assert tc.count == len(expected)
        assert tc.times == pytest.approx(expected[:MAX_LISTED_CROSSING_TIMES])
        assert (len(tc.times) == MAX_LISTED_CROSSING_TIMES) == (
            len(expected) > MAX_LISTED_CROSSING_TIMES
        )


# ---------- interpolate_temperature ----------


def test_temperature_linear_interpolation():
    value, points, error = interpolate_temperature([0, 10], [20, 10], 5, 10)
    assert error is None
    assert value == pytest.approx(15)
    assert points == [(0, 20), (10, 10)]


def test_temperature_exact_sample():
    value, points, error = interpolate_temperature([0, 10], [20, 10], 10, 5)
    assert error is None
    assert value == 10
    assert points == [(10, 10)]


def test_temperature_gap_over_limit_rejected():
    value, points, error = interpolate_temperature([0, 10], [20, 10], 5, 9.9)
    assert value is None and points == []
    assert "超过允许的最大插值间隔" in error


def test_temperature_gap_at_limit_allowed():
    value, _, error = interpolate_temperature([0, 10], [20, 10], 5, 10)
    assert error is None
    assert value == pytest.approx(15)


def test_temperature_no_extrapolation():
    for q in (-0.1, 10.1):
        value, _, error = interpolate_temperature([0, 10], [20, 10], q, 100)
        assert value is None
        assert "不外推" in error


def test_temperature_empty_series():
    value, _, error = interpolate_temperature([], [], 1, 10)
    assert value is None
    assert "无温度记录" in error


# ---------- recheck_job ----------


def _job(down_p, down_t, up_p, up_t, pressures, lag=1.0, gap=2.0):
    down = SegmentSeries(
        [t for t, _ in down_p], [p for _, p in down_p],
        [t for t, _ in down_t], [v for _, v in down_t],
    )
    up = SegmentSeries(
        [t for t, _ in up_p], [p for _, p in up_p],
        [t for t, _ in up_t], [v for _, v in up_t],
    )
    return recheck_job(down, up, pressures, lag, gap)


def _simple_profile():
    down_p = [(0, 0), (1, 50), (2, 100), (3, 150), (4, 200)]
    down_t = [(0, 20.0), (1, 17.5), (2, 15.0), (3, 12.5), (4, 10.0)]
    up_p = [(10, 200), (11, 150), (12, 100), (13, 50), (14, 0)]
    up_t = [(10, 10.5), (11, 13.0), (12, 15.5), (13, 18.0), (14, 20.5)]
    return down_p, down_t, up_p, up_t


def test_recheck_ok_delta_is_upcast_minus_downcast():
    down_p, down_t, up_p, up_t = _simple_profile()
    (res,) = _job(down_p, down_t, up_p, up_t, [100], lag=1.0, gap=2.0)
    assert res["status"] == "ok"
    # 下放 t=2 经过, 查 t=3 -> 12.5; 回收 t=12 经过, 查 t=13 -> 18.0
    assert res["delta_temperature"] == pytest.approx(18.0 - 12.5)
    assert res["downcast"]["crossing"]["time"] == 2
    assert res["upcast"]["crossing"]["time"] == 12
    assert res["downcast"]["temperature_query_time"] == 3
    assert res["upcast"]["temperature_query_time"] == 13
    # 返回用到的压力、温度记录
    assert res["downcast"]["crossing"]["pressure_points"] == [
        {"t": 2, "pressure": 100}
    ]
    assert res["upcast"]["temperature_points"] == [{"t": 13, "temperature": 18.0}]


def test_recheck_linear_crossing_uses_lag():
    down_p, down_t, up_p, up_t = _simple_profile()
    (res,) = _job(down_p, down_t, up_p, up_t, [60], lag=1.0, gap=2.0)
    assert res["status"] == "ok"
    # 下放: t=1(50)->t=2(100), tc=1.2, 查 t=2.2 -> 15 + 0.2*(12.5-15) = 14.5
    # 回收: t=12(100)->t=13(50), tc=12.8, 查 t=13.8 -> 18 + 0.8*(20.5-18) = 20.0
    assert res["downcast"]["crossing"]["time"] == pytest.approx(1.2)
    assert res["downcast"]["temperature"] == pytest.approx(14.5)
    assert res["upcast"]["temperature"] == pytest.approx(20.0)
    assert res["delta_temperature"] == pytest.approx(5.5)


def test_recheck_no_crossing_gives_reason():
    down_p, down_t, up_p, up_t = _simple_profile()
    (res,) = _job(down_p, down_t, up_p, up_t, [250])
    assert res["status"] == "no_delta"
    assert res["delta_temperature"] is None
    assert "下放段未经过该压力" in res["reason"]
    assert "回收段未经过该压力" in res["reason"]
    assert res["downcast"]["crossing_count"] == 0


def test_recheck_multiple_crossings_gives_reason():
    down_p = [(0, 0), (1, 100), (2, 0), (3, 100), (4, 0)]
    down_t = [(0, 1.0), (1, 2.0), (2, 3.0), (3, 4.0), (4, 5.0)]
    up_p = [(10, 0), (11, 100), (12, 0)]
    up_t = [(10, 1.0), (11, 2.0), (12, 3.0)]
    (res,) = _job(down_p, down_t, up_p, up_t, [50])
    assert res["status"] == "no_delta"
    assert "下放段多次经过该压力(4 次)" in res["reason"]
    assert res["downcast"]["crossing_count"] == 4
    assert res["upcast"]["crossing_count"] == 2  # 回收段也两次经过
    assert "回收段多次经过该压力(2 次)" in res["reason"]


def test_recheck_segments_reported_independently():
    # 下放段折返多次经过, 回收段只经过一次: 该档不给温差,
    # 但回收段仍按自己的 1 次经过给出 crossing 与温度采样依据
    down_p = [(0, 0), (1, 100), (2, 0), (3, 100), (4, 0)]
    down_t = [(0, 1.0), (1, 2.0), (2, 3.0), (3, 4.0), (4, 5.0)]
    up_p = [(10, 100), (11, 50), (12, 0)]
    up_t = [(10, 10.0), (11, 11.0), (12, 12.0)]
    (res,) = _job(down_p, down_t, up_p, up_t, [50], lag=0.0, gap=2.0)
    assert res["status"] == "no_delta"
    assert "下放段多次经过该压力(4 次)" in res["reason"]
    assert res["upcast"]["crossing_count"] == 1
    assert res["upcast"]["crossing"]["kind"] == KIND_EXACT
    assert res["upcast"]["temperature"] == pytest.approx(11.0)
    assert res["upcast"]["temperature_points"] == [{"t": 11, "temperature": 11.0}]


def test_recheck_dwell_reported_as_multiple():
    down_p = [(0, 0), (1, 100), (2, 100), (3, 100), (4, 200)]
    down_t = [(0, 1.0), (1, 2.0), (2, 3.0), (3, 4.0), (4, 5.0)]
    up_p = [(10, 200), (11, 100), (12, 0)]
    up_t = [(10, 5.0), (11, 4.0), (12, 3.0)]
    (res,) = _job(down_p, down_t, up_p, up_t, [100])
    assert res["status"] == "no_delta"
    assert res["downcast"]["crossing_count"] == 3
    assert res["downcast"]["has_dwell_crossing"] is True
    assert "恒压停留" in res["reason"]


def test_recheck_truncated_crossing_times():
    # 下放段 60 个来回: 120 次经过, 只列最早 50 个时刻并置截断标记
    times = list(range(121))
    down_p = [(t, 0 if t % 2 == 0 else 100) for t in times]
    down_t = [(t, float(t)) for t in times]
    up_p = [(200, 100), (201, 0)]
    up_t = [(200, 200.0), (201, 201.0)]
    (res,) = _job(down_p, down_t, up_p, up_t, [50], lag=0.0, gap=2.0)
    assert res["status"] == "no_delta"
    down = res["downcast"]
    assert down["crossing_count"] == 120
    assert down["crossing_times_truncated"] is True
    assert len(down["crossing_times"]) == MAX_LISTED_CROSSING_TIMES
    assert down["crossing_times"][0] == pytest.approx(0.5)
    assert down["crossing_times"][-1] == pytest.approx(49.5)
    assert "crossing" not in down  # core 层多次经过不放单次明细键
    # 回收段只经过一次, 仍独立给出明细
    assert res["upcast"]["crossing_count"] == 1
    assert res["upcast"]["crossing"]["kind"] == KIND_LINEAR


def test_recheck_missing_temperature_still_counts_crossing():
    down_p, down_t, up_p, up_t = _simple_profile()
    # 目标 0: 两段的边界采样点恰好命中, 经过次数照算;
    # 回收段经过时刻 t=14, 加滞后 1s -> 15 超出温度记录范围 -> 缺温不给温差
    (res,) = _job(down_p, down_t, up_p, up_t, [0], lag=1.0, gap=2.0)
    assert res["status"] == "no_delta"
    assert res["downcast"]["crossing_count"] == 1
    assert res["upcast"]["crossing_count"] == 1
    assert "不外推" in res["reason"]
    assert res["upcast"]["temperature_error"] is not None


def test_recheck_temperature_gap_over_limit():
    down_p = [(0, 0), (1, 100), (2, 200)]
    down_t = [(0, 20.0), (10, 10.0)]  # 间隔 10s
    up_p = [(20, 200), (21, 100), (22, 0)]
    up_t = [(20, 10.0), (21, 12.0), (22, 14.0)]
    (res,) = _job(down_p, down_t, up_p, up_t, [100], lag=0.5, gap=2.0)
    assert res["status"] == "no_delta"
    assert "超过允许的最大插值间隔" in res["reason"]
    assert res["downcast"]["crossing_count"] == 1


def test_recheck_duplicate_targets_checked_once():
    down_p, down_t, up_p, up_t = _simple_profile()
    results = _job(down_p, down_t, up_p, up_t, [100, 100, 60, 100])
    assert [r["pressure"] for r in results] == [100, 60]


def test_recheck_empty_pressure_segment():
    down = SegmentSeries([], [], [(0, 1.0)], [1.0])
    up_p = [(10, 0), (11, 100)]
    up_t = [(10, 1.0), (11, 2.0)]
    up = SegmentSeries([t for t, _ in up_p], [p for _, p in up_p],
                       [t for t, _ in up_t], [v for _, v in up_t])
    (res,) = recheck_job(down, up, [50], 1.0, 2.0)
    assert res["status"] == "no_delta"
    assert "下放段无压力记录" in res["reason"]


def test_non_increasing_time_rejected():
    down = SegmentSeries([0, 0], [1, 2], [], [])
    up = SegmentSeries([0, 1], [1, 2], [], [])
    with pytest.raises(ValueError, match="严格递增"):
        recheck_job(down, up, [1], 0.0, 1.0)
