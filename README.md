# CTD 同压温差复标核对

CTD 探头下放(downcast)与回收(upcast)经过同一压力时的温差是复标依据。本服务用
FastAPI 提供核对接口: 接收一次作业的两段记录(每段分开给出同一时钟上的压力与温度
读数), 对提交的一组待核压力, 给出**回收减下放**的温差; 多次经过或缺数据时逐压力
说明原因, 不给温差。

## 核对规则

1. **经过时刻**: 按相邻压力点线性插值求得经过待核压力的时刻。
2. **同一采样点只算一次**: 采样点恰好等于待核压力时, 虽然左右两个相邻区间都经过
   该点, 只计一次经过。
3. **恒压停留算多次**: 连续多个采样点等于待核压力(恒压停留)时, 每个采样点各计
   一次, 因此停留必然构成"多次经过", 不给温差。
4. **各经过一次才给温差**: 下放段与回收段各自恰好经过该压力一次时, 在各自经过
   时刻加上温度滞后秒数, 用**本段**温度读数线性取值; 温差 = 回收段温度 − 下放段
   温度。
5. **不跨超限间隔、不外推**: 温度查询时刻落在超过`max_interp_gap_seconds`的采样
   间隔内, 或超出温度记录范围时, 视为缺数据, 不给温差。
6. **缺温照算经过次数**: 经过次数只由压力记录决定; 即使温度缺失, 响应中仍给出
   `crossing_count` 与经过时刻。
7. **批量不重扫、整批计数、时刻封顶 50**: 多个待核压力只对每段原始记录扫一趟
   (恒值游程与相邻区间沿时间方向融合处理); 相邻压力区间跨过的整批待核档用
   差分计数统一 +1, 次数照计, 与区间跨过多少档无关; 每档最多保存最早 50 个
   经过时刻, 已列满的档后续经过不再逐档插值、不再存放事件, 只保留计数;
   恒压标记一旦置位覆盖整段停留, 不随时刻截断丢失。只有恰好经过一次的档才
   保留那次经过的采样点明细。
8. **两段独立报告**: 任一段多次经过时该档不给温差, 另一段仍按自己的经过次数
   独立给出 `crossing_count`、经过时刻以及(恰好一次时)温度与采样依据。

## 目录结构

```
app/
  main.py      # FastAPI 入口: /health 与 /api/v1/ctd/recheck
  schemas.py   # 请求/响应模型(pydantic)
  core.py      # 核心算法: 经过判定、温度取值、逐压力核对
tests/         # pytest: 核心算法 + 接口测试(38 个用例)
examples/
  request.json               # 干净剖面示例(含未经过压力)
  request_edge_cases.json    # 边界示例(恒压停留/温度空洞/缺温)
  request_recheck_demo.json  # 折返 + 恒压停留 + 时刻截断综合演示
Dockerfile
docker-compose.yml
requirements.txt           # 运行依赖(镜像内安装)
requirements-dev.txt       # 测试依赖
```

## 启动

### Docker Compose(推荐)

```bash
docker compose up --build
```

服务监听 `http://localhost:8000`, 接口文档见 `http://localhost:8000/docs`。

### 本地开发

```bash
pip install -r requirements.txt -r requirements-dev.txt
uvicorn app.main:app --reload
pytest            # 运行测试
```

## API

### `POST /api/v1/ctd/recheck`

请求体:

| 字段 | 类型 | 说明 |
| --- | --- | --- |
| `downcast.pressure[]` | `{t, pressure}` | 下放段压力读数, `t` 秒, 严格递增 |
| `downcast.temperature[]` | `{t, temperature}` | 下放段温度读数, 同一时钟 |
| `upcast.*` | 同上 | 回收段记录 |
| `pressures` | `number[]` | 待核压力(dbar), 重复值只核对一次 |
| `temp_lag_seconds` | `number >= 0` | 温度滞后秒数, 加在经过时刻上 |
| `max_interp_gap_seconds` | `number > 0` | 允许的最大温度插值间隔(秒) |

响应: `results[]` 每个待核压力一项。

- `status = "ok"`: 给出 `delta_temperature`(回收减下放)以及两段各自用到的
  压力记录(`crossing.pressure_points`)与温度记录(`temperature_points`)。
- `status = "no_delta"`: 不给温差, `reason` 逐压力说明原因(未经过/多次经过
  含恒压停留/温度间隔超限/超范围不外推/无记录); 两段明细中仍给出
  `crossing_count`、`crossing_times` 等核对依据。
- `crossing.kind`: `linear`(相邻点插值) / `exact`(采样点恰好命中) /
  `dwell`(恒压停留)。

输入校验失败(时间戳未严格递增、滞后秒数为负、待核压力为空、NaN 等)返回 422。

### `GET /health`

健康检查, 返回 `{"status": "ok"}`。

## 可试的 API 请求

启动服务后:

```bash
# 示例 1: 0~200 dbar 干净剖面, 滞后 2s, 最大插值间隔 5s
curl -s -X POST http://localhost:8000/api/v1/ctd/recheck \
  -H 'content-type: application/json' \
  --data-binary @examples/request.json | python3 -m json.tool

# 示例 2: 恒压停留(50 dbar 停 3 个采样点)、温度记录空洞、未经过压力
curl -s -X POST http://localhost:8000/api/v1/ctd/recheck \
  -H 'content-type: application/json' \
  --data-binary @examples/request_edge_cases.json | python3 -m json.tool

# 示例 3: 反复折返(30/50 dbar 各上百次经过, 时刻截断到最早 50 个)、
# 30 dbar 恒压停留 30 个采样点、250 dbar 两段均未经过;
# 回收段对每档仍只经过一次, 独立报告自己的 crossing 与温度依据
curl -s -X POST http://localhost:8000/api/v1/ctd/recheck \
  -H 'content-type: application/json' \
  --data-binary @examples/request_recheck_demo.json | python3 -m json.tool

curl -s http://localhost:8000/health
```

也可以在浏览器打开 `http://localhost:8000/docs`, 用内置示例直接试。

## 实测结果

### 单元/接口测试

`python3 -m pytest tests/ -q` → **38 passed**(经过判定、恒压停留、同一采样点
去重、批量与逐压力朴素扫描随机对拍、大规模折返 + 上千待核档对拍、时刻截断到
最早 50 个、恒压标记在截断后仍保留、宽区间整批计数、两段独立报告、温度插值/
超限/不外推、缺温照算经过次数、422 校验等)。

另用独立脚本做过两轮对拍(非仓库内测试):

- 2000 点折返/恒压混合剖面 × 201 个待核档: 每档次数与最早时刻均与逐压力朴素
  扫描一致; 截断档(382 次)与恒压档(1032 次)时刻列表均封顶 50;
- 1200 点折返 × 1500 个待核档: 各档 1199 次经过全部计数正确, 每档只存 50 个
  时刻, 进程峰值 RSS 约 15 MB。

### 本地起服务实测(uvicorn, 与镜像内同一入口)

示例 1(`examples/request.json`, 待核 50/100/150/250 dbar):

```
50.0  ok        2.1999999999999993   None
100.0 ok        2.1999999999999993   None
150.0 ok        2.2                  None
250.0 no_delta  None                 下放段未经过该压力; 回收段未经过该压力
```

示例 2(`examples/request_edge_cases.json`, 待核 30/50/55/90 dbar):

- 30 dbar: `ok`, 温差 0.0(两段各精确命中一次);
- 50 dbar: `no_delta`, 原因"下放段多次经过该压力(3 次, 含恒压停留)",
  经过时刻 [5, 6, 7]s 全部列出;
- 55 dbar: `no_delta`, 下放段线性插值经过时刻 7.5s, 查询时刻 8.5s 落在 5s
  温度空洞(> 3s 上限), 原因"温度数据缺失: …超过允许的最大插值间隔",
  两段 `crossing_count` 仍为 1(缺温照算经过次数);
- 90 dbar: `no_delta`, 两段均未经过。

示例 3(`examples/request_recheck_demo.json`, 待核 30/50/250 dbar, uvicorn
实测):

- 30 dbar: `no_delta`, 下放段 147 次经过(117 次折返 + 30 个恒压停留采样点),
  `has_dwell_crossing=true`、`crossing_times_truncated=true`, 只列最早 50 个
  时刻(0.3s … 49.7s); 回收段仍独立报告 1 次 exact 经过(t=202s)与温度 12.5°C;
- 50 dbar: `no_delta`, 下放段 119 次折返经过(无恒压), 时刻截断到最早 50 个
  (0.5s … 49.5s); 回收段 1 次 exact 经过(t=201s), 温度 11.0°C;
- 250 dbar: `no_delta`, 两段 `crossing_count=0`, 原因"两段均未经过该压力"。

`/health` 与 `/docs`(Swagger UI)均正常。

## 未完成项 / 限制

- 本交付环境没有 Docker/容器运行时, `docker compose up --build` 未能在本机
  实跑; 已对 `docker-compose.yml` 做 YAML 解析校验、对 `Dockerfile` 做静态
  结构核对, 镜像入口 `uvicorn app.main:app` 与本地实测完全一致, 依赖版本在
  `requirements.txt` 锁定。请在有 Docker 的环境执行
  `docker compose up --build` 后用下文 curl 复验。
- 采样点"恰好等于"待核压力按浮点精确相等判定; 若记录存在舍入噪声, 调用方
  应先对压力值做约定精度的归整。
- 时间戳要求段内严格递增, 不满足时整个请求返回 422(不做乱序自动修复)。
- 每档只保留最早 50 个经过时刻与(恰好一次时的)单次明细; 第 51 次及以后的
  经过不返回时刻与采样点, 但 `crossing_count` 仍是全量次数。
- 服务本身无鉴权与持久化, 按内网工具定位; 如需对外暴露应自行加网关鉴权。
