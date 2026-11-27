"""CTD 下放/回收同压温差核对的核心算法。

业务背景: CTD 探头下放(downcast)与回收(upcast)经过同一压力时的温差是复标依据。
船上复标时一段反复折返的剖面可能多次扫过上千个待核压力档, 本模块按
"逐段逐档算全经过次数, 最多列出最早 50 个时刻" 的方式组织扫描。

规则约定:
- 各段记录使用同一时钟, 时间戳(秒)在段内必须严格递增;
- 经过时刻按相邻压力点线性插值求得;
- 采样点恰好等于目标压力时, 同一采样点只算一次经过;
- 目标压力上的恒压停留(连续多个采样点等于目标压力)每个采样点各算一次,
  因此恒压停留必然构成"多次经过", 不给温差; 恒压标记覆盖整段停留,
  与时刻列表是否截断无关;
- 下放与回收各经过该压力恰好一次时, 才在各自经过时刻加上温度滞后秒数,
  用本段温度读数线性取值; 不跨超过上限的采样间隔, 不外推;
- 任一段多次经过时该档不给温差, 另一段仍按自己的经过次数独立报告;
- 经过次数只由压力记录决定, 温度缺失不影响经过次数的统计。

扫描与存放策略(见 find_crossings_batch):
- 恒值游程与相邻区间在同一个沿时间方向的循环中处理, 事件天然按经过时刻
  有序, 保存下来的前 50 个时刻即"最早 50 个", 无需事后排序;
- 一个相邻压力区间跨过的整批待核档用差分计数统一 +1, 次数照计,
  与区间跨过多少档无关; 已列满 50 个时刻的档不再逐档插值、不再存放
  经过事件, 只保留计数与恒压标记;
- 只有恰好经过一次的档才保留那次经过的采样点明细, 供温度取值与采样依据。
"""
from __future__ import annotations

import bisect
from dataclasses import dataclass, field
from typing import Optional

# 经过方式
KIND_LINEAR = "linear"  # 相邻压力点线性插值得到的经过
KIND_EXACT = "exact"    # 采样点恰好等于目标压力(只算一次)
KIND_DWELL = "dwell"    # 恒压停留中的采样点(每点算一次)

# 响应中最多列出的经过时刻个数, 防止恒压停留/折返样本过多时报文过大
MAX_LISTED_CROSSING_TIMES = 50


@dataclass(frozen=True)
class Crossing:
    """一次经过目标压力的事件; 仅在该档恰好经过一次时保留。"""

    time: float
    kind: str
    # 用到的压力记录 ((t, pressure), ...), linear 为 2 条, 其余为 1 条
    points: tuple


@dataclass
class TargetCrossings:
    """一个待核压力在一段记录上的经过汇总。

    折返剖面下经过次数可能远大于已保存的时刻数: 只固定保存最早的
    MAX_LISTED_CROSSING_TIMES 个时刻, 总次数由差分计数给出。
    """

    # 经过总次数(可能大于 len(times))
    count: int = 0
    # 最早的若干次经过时刻(至多 50 个, 按经过时间升序)
    times: list = field(default_factory=list)
    # 是否存在恒压停留经过; 直接置位, 不随时刻截断丢失, 覆盖整段停留
    has_dwell: bool = False
    # 恰好经过一次时的那次经过(多次/未经过时为 None, 不堆积事件明细)
    first_crossing: Optional[Crossing] = None

    def record(self, time: float, kind: str, points: tuple) -> None:
        """登记一次经过事件; 已列满时刻的档只调用计数, 不走到这里。"""
        if self.first_crossing is None:
            self.first_crossing = Crossing(time, kind, points)
        if len(self.times) < MAX_LISTED_CROSSING_TIMES:
            self.times.append(time)


@dataclass
class SegmentSeries:
    """一段(下放或回收)的原始记录: 压力序列与温度序列, 同一时钟。"""

    pressure_times: list
    pressure_values: list
    temperature_times: list
    temperature_values: list

    def validate(self, name: str) -> None:
        _check_strictly_increasing(self.pressure_times, f"{name}.pressure")
        _check_strictly_increasing(self.temperature_times, f"{name}.temperature")

    @property
    def has_pressure(self) -> bool:
        return len(self.pressure_times) > 0


def _check_strictly_increasing(times, name: str) -> None:
    for i in range(1, len(times)):
        if times[i] <= times[i - 1]:
            raise ValueError(
                f"{name} 的时间戳必须严格递增, 第 {i} 个采样点违反: "
                f"{times[i - 1]} -> {times[i]}"
            )


def find_crossings_batch(times, pressures, targets):
    """一趟扫描为所有待核压力统计经过, 不为每个压力重扫原始记录。

    处理顺序与时间方向一致(恒值游程 + 游程末端到下一采样点的区间),
    因此登记的经过时刻天然升序:

    1. 恒值游程: 孤立命中计 1 次(exact), 恒压停留每个采样点各计 1 次
       (dwell, 置 has_dwell); 次数以差分计数累加, 时刻只在未满 50 个时保存;
    2. 非恒值相邻区间: 二分定位开区间 (lo, hi) 内的全部待核档, 用差分
       计数整批 +1——区间跨过多少档都是 O(1) 次计数操作; 仅对仍未满
       50 个时刻的档做线性插值并保存时刻, 已列满的档次数照计但省去
       逐档插值与存放;
    3. 扫描结束做一次差分前缀和, 得到各档总次数; 仅 count == 1 的档
       保留 first_crossing 明细。

    返回 {目标压力: TargetCrossings}。
    """
    uniq = sorted(set(targets))
    target_index = {p: k for k, p in enumerate(uniq)}
    m = len(uniq)
    state = [TargetCrossings() for _ in range(m)]
    # 差分计数: 前缀和即为各档经过总次数; 区间整批 +1 只动两个端点
    count_diff = [0] * (m + 1)

    n = len(times)
    i = 0
    while i < n:
        # 恒值游程 pressures[i..j]
        j = i
        while j + 1 < n and pressures[j + 1] == pressures[i]:
            j += 1
        run_value = pressures[i]
        k = target_index.get(run_value)
        if k is not None:
            run_len = j - i + 1
            # 恒压停留: 每个采样点各计一次; 孤立命中 run_len == 1。
            # 点更新等价于区间 [k, k+1) 的差分, 不会波及其它待核档。
            count_diff[k] += run_len
            count_diff[k + 1] -= run_len
            if j > i:
                state[k].has_dwell = True  # 恒压标记覆盖整段, 与截断无关
            kind = KIND_DWELL if j > i else KIND_EXACT
            for r in range(i, j + 1):
                # 已列满时只保留计数, 不再存放时刻
                if len(state[k].times) < MAX_LISTED_CROSSING_TIMES:
                    state[k].record(
                        times[r], kind, ((times[r], run_value),)
                    )
        # 游程右边界 j 与下一采样点 j+1 构成非恒值区间(恒值部分已在游程处理)
        if j + 1 < n:
            _scan_interval(times, pressures, j, uniq, state, count_diff)
        i = j + 1

    result = {}
    running = 0
    for k, target in enumerate(uniq):
        running += count_diff[k]
        st = state[k]
        st.count = running
        if running != 1:
            # 多次经过/未经过: 不保留单次明细, 避免折返剖面的事件堆积
            st.first_crossing = None
        result[target] = st
    return result


def _scan_interval(times, pressures, i, uniq, state, count_diff) -> None:
    """处理相邻区间 pressures[i] -> pressures[i+1] 上的全部待核档。"""
    p0, p1 = pressures[i], pressures[i + 1]
    if p0 == p1:
        return  # 恒值区间不产生插值经过, 停留已在游程中统计
    lo, hi = (p0, p1) if p0 < p1 else (p1, p0)
    left = bisect.bisect_right(uniq, lo)   # 目标须严格大于 lo
    right = bisect.bisect_left(uniq, hi)   # 目标须严格小于 hi
    if left >= right:
        return
    # 整批计数: 区间内每个待核档各经过一次, 与区间跨过多少档无关
    count_diff[left] += 1
    count_diff[right] -= 1

    t0, t1 = times[i], times[i + 1]
    span = t1 - t0
    dp = p1 - p0
    for k in range(left, right):
        st = state[k]
        if len(st.times) >= MAX_LISTED_CROSSING_TIMES:
            # 已列满 50 个时刻: 次数已由差分计入, 省去逐档插值和存放
            continue
        target = uniq[k]
        frac = (target - p0) / dp
        tc = t0 + frac * span
        st.record(tc, KIND_LINEAR, ((t0, p0), (t1, p1)))


def interpolate_temperature(times, temps, query_time, max_gap):
    """在 query_time 处用本段温度读数线性取值。

    返回 (value, points, error):
    - 成功: (温度值, 用到的 1~2 条 (t, temperature) 记录, None)
    - 失败: (None, [], 原因); 不跨超过 max_gap 的采样间隔, 不在记录范围外外推。
    """
    m = len(times)
    if m == 0:
        return None, [], "无温度记录"
    if query_time < times[0] or query_time > times[-1]:
        return None, [], (
            f"温度查询时刻 {query_time} 超出温度记录范围 "
            f"[{times[0]}, {times[-1]}], 不外推"
        )
    idx = bisect.bisect_left(times, query_time)
    if idx < m and times[idx] == query_time:
        return temps[idx], [(times[idx], temps[idx])], None
    lo, hi = idx - 1, idx
    gap = times[hi] - times[lo]
    if gap > max_gap:
        return None, [], (
            f"温度查询时刻 {query_time} 所在采样间隔 {gap}s "
            f"超过允许的最大插值间隔 {max_gap}s"
        )
    frac = (query_time - times[lo]) / gap
    value = temps[lo] + frac * (temps[hi] - temps[lo])
    return value, [(times[lo], temps[lo]), (times[hi], temps[hi])], None


def _segment_report(tc: TargetCrossings, series: SegmentSeries,
                    temp_lag, max_gap, label):
    """生成一个段在一个待核压力上的核对明细与问题列表。"""
    count = tc.count
    report = {
        "crossing_count": count,
        # 扫描沿时间方向进行, 保存的即最早的至多 50 个时刻
        "crossing_times": list(tc.times),
        "crossing_times_truncated": count > MAX_LISTED_CROSSING_TIMES,
        "has_dwell_crossing": tc.has_dwell,
    }
    problems = []
    if count == 0:
        if series.has_pressure:
            problems.append(f"{label}未经过该压力")
        else:
            problems.append(f"{label}无压力记录")
    elif count > 1:
        dwell_note = ", 含恒压停留" if tc.has_dwell else ""
        problems.append(f"{label}多次经过该压力({count} 次{dwell_note})")
    else:
        # 恰好经过一次: 按原规则在经过时刻 + 滞后秒数处取本段温度
        crossing = tc.first_crossing
        report["crossing"] = {
            "time": crossing.time,
            "kind": crossing.kind,
            "pressure_points": [
                {"t": t, "pressure": p} for t, p in crossing.points
            ],
        }
        query_time = crossing.time + temp_lag
        report["temperature_query_time"] = query_time
        value, points, error = interpolate_temperature(
            series.temperature_times,
            series.temperature_values,
            query_time,
            max_gap,
        )
        if error is not None:
            # 一次经过缺温也照算经过次数: crossing_count 已给出, 只记温度问题
            report["temperature_error"] = error
            problems.append(f"{label}温度数据缺失: {error}")
        else:
            report["temperature"] = value
            report["temperature_points"] = [
                {"t": t, "temperature": v} for t, v in points
            ]
    return report, problems


def recheck_job(downcast: SegmentSeries, upcast: SegmentSeries,
                pressures, temp_lag, max_gap):
    """核对一次作业: 对每个待核压力给出回收减下放的温差或失败原因。"""
    downcast.validate("downcast")
    upcast.validate("upcast")

    # 待核压力去重并保持提交顺序
    ordered_targets = list(dict.fromkeys(pressures))

    down_events = find_crossings_batch(
        downcast.pressure_times, downcast.pressure_values, ordered_targets
    )
    up_events = find_crossings_batch(
        upcast.pressure_times, upcast.pressure_values, ordered_targets
    )

    results = []
    for target in ordered_targets:
        # 两段各自按自己的经过次数独立报告; 任一段多次经过只影响该段明细
        down_report, down_problems = _segment_report(
            down_events[target], downcast, temp_lag, max_gap, "下放段"
        )
        up_report, up_problems = _segment_report(
            up_events[target], upcast, temp_lag, max_gap, "回收段"
        )
        problems = down_problems + up_problems
        result = {
            "pressure": target,
            "downcast": down_report,
            "upcast": up_report,
        }
        if problems:
            result["status"] = "no_delta"
            result["delta_temperature"] = None
            result["reason"] = "; ".join(problems)
        else:
            # 回收减下放
            result["status"] = "ok"
            result["delta_temperature"] = (
                up_report["temperature"] - down_report["temperature"]
            )
            result["reason"] = None
        results.append(result)
    return results
