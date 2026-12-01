# 地球物理學作業 8-2：重力異常計算與程式實作完整報告

> 本報告整合自 [`problem/problem_8-2.md`](problem/problem_8-2.md)、[`solution.md`](solution.md) 與 [`README.md`](README.md)（並納入 [`ANTIGRAVITY_PROMPT.md`](ANTIGRAVITY_PROMPT.md) 之驗收與驗證標準），適合直接作為 GitHub 專案報告首頁與技術文件使用。  
> 互動式可愛網頁版報告請見專案根目錄的 [`index.html`](index.html)（可直接啟用 GitHub Pages 預覽）。

---

## 目錄

1. [題目原文與測站資料](#1-題目原文與測站資料)
2. [理論公式與物理背景](#2-理論公式與物理背景)
3. [完整計算步驟與答案總覽](#3-完整計算步驟與答案總覽)
4. [結果的物理意義與關鍵比較](#4-結果的物理意義與關鍵比較)
5. [常數近似差異說明](#5-常數近似差異說明)
6. [計算程式碼深度介紹（`src/gravity_anomaly.py`）](#6-計算程式碼深度介紹srcgravity_anomalypy)
7. [專案架構與執行驗證方式](#7-專案架構與執行驗證方式)
8. [資料來源與參考文獻](#8-資料來源與參考文獻)

---

## 1. 題目原文與測站資料

### 1.1 題目（Problem 8-2）

> **Given the following data for a gravity station:**
>
> - **Latitude**: `48.1195° N`
> - **Longitude**: `12.1878° E`
> - **Elevation**: `487.9 m`
> - **Observed gravity**: `980,717.39 mGal`
>
> **(a)** Calculate the:
> 1. theoretical gravity;
> 2. free air correction;
> 3. Bouguer correction;
> 4. free air gravity anomaly;
> 5. Bouguer gravity anomaly.
>
> **(b)** Suppose that the gravity station in (a) had exactly the same latitude, longitude and observed gravity, but it was located on the surface of the ocean, over a water depth of `487.9 m`. Recompute the free-air and Bouguer gravity anomalies.

### 1.2 輸入參數整理（對應 `data/station.json`）

| 項目 | 符號 | 數值 | 備註 |
|---|---|---|---|
| 緯度 | $\phi$ | $48.1195^\circ\text{ N}$ | 決定理論重力 $g_t$ |
| 經度 | $\lambda$ | $12.1878^\circ\text{ E}$ | **不參與** 1967 重力公式計算，僅用於標定測站位置 |
| 測站海拔（陸地） | $h$ | $487.9\text{ m}$ | 第 (b) 小題位於海面，故 $h = 0\text{ m}$ |
| 水深（海上） | $h_w$ | $487.9\text{ m}$ | 僅用於第 (b) 小題計算海上布蓋校正 |
| 觀測重力 | $g$ | $980{,}717.39\text{ mGal}$ | 測站實測值 |

> **單位換算**：所有重力與校正值單位為 **mGal**，高度／水深為 **m**，密度為 **g/cm³**。  
> $1\text{ Gal} = 1\text{ cm/s}^2 = 0.01\text{ m/s}^2$，因此 **$1\text{ mGal} = 10^{-5}\text{ m/s}^2$**。

---

## 2. 理論公式與物理背景

本作業完全採用課堂講義提供的公式與標準常數：

### 2.1 理論重力（1967 參考重力公式）

$$
g_t = g_e\left(1 + 0.005278895\sin^2\phi + 0.000023462\sin^4\phi\right)
$$

- $g_e = 978{,}031.85\text{ mGal}$（赤道理論重力）
- $\phi$ 為測站緯度（度）
- **物理意義**：已同時納入地球扁率（赤道半徑較大 $\rightarrow$ 重力較小）與地球自轉離心力（赤道離心力最大 $\rightarrow$ 重力較小）的影響。
- **邊界檢查**：$\phi = 0^\circ$ 時 $g_t = 978{,}031.85\text{ mGal}$；$\phi = 90^\circ$ 時 $g_t \approx 983{,}217.72\text{ mGal}$。

### 2.2 自由空間校正 FAC（Free-Air Correction）

測站海拔越高，距離地心越遠，重力越小。由 $g = GM/R^2$ 微分可得垂直重力梯度：

$$
\frac{dg}{dR} = -\frac{2g}{R} \approx -0.308\text{ mGal/m}
$$

把高處觀測值拉回海平面基準面（大地水準面）時，必須**加回**隨高度損失的重力：

$$
\text{FAC} = 0.308 \times h \quad (\text{mGal})
$$

### 2.3 陸地布蓋校正 BC（Bouguer Correction, on land）

測站與海平面之間的那層岩石（簡化為無限延伸水平板）自身具有質量與萬有引力，會讓高處測到的重力偏大，因此必須**減去**這層岩石的引力：

$$
\text{BC} = 0.0419\,\rho\,h \quad (\text{mGal}), \qquad \rho\ \text{單位為 g/cm}^3
$$

取標準地殼減縮密度 $\rho = 2.67\text{ g/cm}^3$（花崗岩典型密度）：

$$
\text{BC} = 0.0419 \times 2.67 \times h \approx 0.112\,h \quad (\text{mGal})
$$

### 2.4 自由空間與布蓋重力異常（陸地）

$$
\Delta g_{fa} = g - g_t + \text{FAC}
$$

$$
\Delta g_B = \Delta g_{fa} - \text{BC}
$$

### 2.5 海上校正與異常（第 b 題）

當測站位於**海面**時，相對於海平面的高度 $h = 0$：

1. **FAC = 0**，因此海上自由空間異常直接簡化為：

   $$
   \Delta g_{fa,\text{sea}} = g - g_t
   $$

2. 測站下方不再是 $2.67\text{ g/cm}^3$ 的岩石，而是深度為 $h_w$、密度為 $\rho_w = 1.03\text{ g/cm}^3$ 的海水層。相對於標準地殼參考密度 $\rho_c = 2.67\text{ g/cm}^3$，海水「少掉」了質量，因此海上布蓋校正為**負值**：

   $$
   \text{BC}_s = 0.0419(\rho_w - \rho_c)h_w = 0.0419(1.03 - 2.67)h_w \approx -0.0687\,h_w
   $$

3. 減去負值相當於**補回**水層相對於岩石的質量虧損：

   $$
   \Delta g_{Bs} = \Delta g_{fa,\text{sea}} - \text{BC}_s = \Delta g_{fa,\text{sea}} + 0.0687\,h_w
   $$

---

## 3. 完整計算步驟與答案總覽

### 3.1 快速答案對照表

| 項目 | 符號 | (a) 陸地測站 ($h = 487.9\text{ m}$) | (b) 海上測站 ($h = 0, h_w = 487.9\text{ m}$) |
|---|---|---:|---:|
| 理論重力 | $g_t$ | `980,900.9082 mGal` | `980,900.9082 mGal` |
| 自由空間校正 | $\text{FAC}$ | `+150.2732 mGal` | `0.0000 mGal` |
| 布蓋校正 | $\text{BC}$ / $\text{BC}_s$ | `+54.6448 mGal` | `-33.5187 mGal` |
| 自由空間異常 | $\Delta g_{fa}$ | `-33.2450 mGal` | `-183.5182 mGal` |
| 布蓋異常 | $\Delta g_B$ / $\Delta g_{Bs}$ | `-87.8898 mGal` | `-149.9995 mGal`（約 `-150.00 mGal`） |

### 3.2 (a) 陸地測站逐步計算

1. **i) 理論重力 $g_t$**
   - $\sin(48.1195^\circ) = 0.74453879$
   - $\sin^2\phi = 0.55433801$，$\sin^4\phi = 0.30729063$
   - $g_t = 978{,}031.85 \times [1 + 0.005278895(0.55433801) + 0.000023462(0.30729063)] = \mathbf{980{,}900.9082\text{ mGal}}$
2. **ii) 自由空間校正 $\text{FAC}$**
   - $\text{FAC} = 0.308 \times 487.9 = \mathbf{+150.2732\text{ mGal}}$
3. **iii) 布蓋校正 $\text{BC}$**
   - $\text{BC} = 0.112 \times 487.9 = \mathbf{+54.6448\text{ mGal}}$
4. **iv) 自由空間重力異常 $\Delta g_{fa}$**
   - $\Delta g_{fa} = 980{,}717.39 - 980{,}900.9082 + 150.2732 = \mathbf{-33.2450\text{ mGal}}$（約 $-3.32 \times 10^{-4}\text{ m/s}^2$）
5. **v) 布蓋重力異常 $\Delta g_B$**
   - $\Delta g_B = -33.2450 - 54.6448 = \mathbf{-87.8898\text{ mGal}}$（約 $-8.79 \times 10^{-4}\text{ m/s}^2$）

### 3.3 (b) 海上測站逐步計算（水深 $487.9\text{ m}$）

1. 緯度與經度不變 $\rightarrow g_t = 980{,}900.9082\text{ mGal}$；測站在海面 $h = 0 \rightarrow \text{FAC} = 0$。
2. **i) 海上自由空間異常 $\Delta g_{fa,\text{sea}}$**
   - $\Delta g_{fa,\text{sea}} = 980{,}717.39 - 980{,}900.9082 + 0 = \mathbf{-183.5182\text{ mGal}}$
3. **ii) 海上布蓋校正 $\text{BC}_s$**
   - $\text{BC}_s = -0.0687 \times 487.9 = \mathbf{-33.5187\text{ mGal}}$
4. **iii) 海上布蓋異常 $\Delta g_{Bs}$**
   - $\Delta g_{Bs} = -183.5182 - (-33.5187) = \mathbf{-149.9995\text{ mGal}} \approx \mathbf{-150.00\text{ mGal}}$

---

## 4. 結果的物理意義與關鍵比較

1. **為什麼陸地自由空間異常 $\Delta g_{fa}$ 是負的（$-33.25\text{ mGal}$）？**  
   即使已經把高度造成的重力損失（$+150.27\text{ mGal}$）加回，觀測重力仍比同緯度的理論參考值小約 $33\text{ mGal}$，代表測站下方可能存在**質量虧損**（密度較低的物質，例如沉積盆地、岩漿庫或深部山根）。
2. **為什麼陸地布蓋異常更負（$-87.89\text{ mGal}$）？**  
   布蓋校正把測站與海平面之間 $487.9\text{ m}$ 厚的岩石板塊引力扣掉之後，剩餘異常變得更負，顯示深部地殼／地函的質量虧損比自由空間異常表現出來的更為顯著。
3. **為什麼海上的自由空間異常比陸地少了約 $150\text{ mGal}$？**  
   在測得相同 $g_{\text{obs}}$ 的前提下，陸地測站位於海拔 $487.9\text{ m}$ 處，計算自由空間異常時會加回 $\text{FAC} = +150.2732\text{ mGal}$；而海上測站位於海平面（$h = 0$），沒有高度折扣（$\text{FAC} = 0$），因此海上的 $\Delta g_{fa}$ 剛好比陸地少了這一段 $\text{FAC}$（$-183.5182 - (-33.2450) = -150.2732\text{ mGal}$）。加上水比地殼輕（$\text{BC}_s$ 為負值），最後補回 $33.5187\text{ mGal}$，得到約 $-150.00\text{ mGal}$ 的布蓋異常。這突顯出**基準面（高度）設定對重力異常解讀的巨大影響**。
4. **數值尺度的直覺感受**  
   $1\text{ mGal} = 10^{-5}\text{ m/s}^2$，所以 $-87.89\text{ mGal}$ 約為 $-0.00088\text{ m/s}^2$，僅佔地球表面正常重力（$\approx 9.8\text{ m/s}^2$）的**十萬分之一**左右，但現代重力儀已足夠靈敏到能藉此推論地下構造。

---

## 5. 常數近似差異說明

| 校正項目 | 講義四捨五入常數 | 未四捨五入精確值 | 本題（$h=487.9\text{ m}$）數值差異 |
|---|---|---|---|
| FAC | `0.308 mGal/m` | `0.3086 mGal/m` | 約差 `0.29 mGal`（網路文獻常見 `0.3086`） |
| BC（陸地） | `0.112 mGal/m` | `0.0419 × 2.67 = 0.111873 mGal/m` | `54.6448` vs `54.5828 mGal`（差 `0.062 mGal`） |
| BC_s（海上） | `-0.0687 mGal/m` | `0.0419 × (1.03 - 2.67) = -0.068716 mGal/m` | `-33.5187` vs `-33.5265 mGal`（差 `0.008 mGal`） |

> 說明：本報告與程式預設採用課堂講義公式表的四捨五入常數（`rounded=True`）；程式中也支援設定 `rounded=False` 以切換至未四捨五入版本。此外，本題計算的是 **simple Bouguer anomaly（簡單布蓋異常）**，尚未納入地形校正（terrain correction）與地球曲率校正（curvature correction）。

---

## 6. 計算程式碼深度介紹（`src/gravity_anomaly.py`）

[`src/gravity_anomaly.py`](src/gravity_anomaly.py) 完全僅使用 Python 3.9+ 標準庫（`math`、`json`、`argparse`、`dataclasses`、`pathlib`），不需額外 `pip install` 任何套件，並採用「**資料與程式分離**」與「**內建自我驗證**」設計。

### 6.1 模組結構總覽

1. **講義常數集中定義區**
   - `G_EQUATOR_MGAL = 978_031.85`、`LAT_COEFF_2 = 0.005278895`、`LAT_COEFF_4 = 0.000023462`
   - `FAC_RATE = 0.308`、`BC_COEFF = 0.0419`、`RHO_LAND = 2.67`、`RHO_WATER = 1.03`、`RHO_CRUST = 2.67`
   - `BC_LAND_RATE = 0.112`、`BC_SEA_RATE = -0.0687`
2. **不可變資料容器（`@dataclass(frozen=True)`）**
   - `Station`：封裝測站輸入（`name`、`latitude_deg`、`longitude_deg`、`elevation_m`、`observed_gravity_mgal`、`water_depth_m`）。
   - `GravityResult`：封裝單一情境（陸地或海上）的 5 個核心輸出欄位，確保計算過程不可被意外竄改。
3. **純函式公式實作（Pure Functions）**
   - `theoretical_gravity(latitude_deg)`：將角度轉弧度 `math.radians(latitude_deg)` 後計算 $\sin^2\phi$ 與 $\sin^4\phi$，回傳 1967 參考重力。
   - `free_air_correction(elevation_m)`：計算 `0.308 * elevation_m`。
   - `bouguer_correction_land(h_m, rounded=True)` 與 `bouguer_correction_sea(h_water_m, rounded=True)`：支援切換講義四捨五入率（預設）或未四捨五入的 `0.0419 * rho` 計算。
   - `free_air_anomaly(...)`、`bouguer_anomaly_land(...)`、`bouguer_anomaly_sea(...)`：海上函式固定傳入 `elevation = 0.0` 計算 `FAC = 0` 後再減去負的 `BC_s`。
4. **統一求解與輸出（`solve` & `format_report`）**
   - `solve(station, rounded=True)` 一次算出 `"station"`、`"land"`、`"sea"` 三個字典，直接匯出成 [`outputs/results.json`](outputs/results.json) 與 ASCII 純文字報告 [`outputs/report.txt`](outputs/report.txt)（避免 Windows 終端機編碼問題）。
5. **12 項自我驗證測試（`self_test()` / `--self-test`）**
   - 內建 12 個 `assert` 級別數值檢查，涵蓋赤道/極點 `g_t`、測站 `g_t`、`FAC`、陸地/海上四捨五入與精確版 `BC`、以及 4 個異常答案，確保修改任何常數或公式時都能立刻驗證正確性。

### 6.2 核心計算程式碼片段

```python
def theoretical_gravity(latitude_deg: float) -> float:
    phi = math.radians(latitude_deg)
    s2 = math.sin(phi) ** 2
    return G_EQUATOR_MGAL * (1.0 + LAT_COEFF_2 * s2 + LAT_COEFF_4 * s2 ** 2)

def free_air_anomaly(g_obs: float, g_t: float, h_m: float) -> float:
    return g_obs - g_t + free_air_correction(h_m)

def bouguer_anomaly_land(g_obs: float, g_t: float, h_m: float, rounded: bool = True) -> float:
    return free_air_anomaly(g_obs, g_t, h_m) - bouguer_correction_land(h_m, rounded)

def bouguer_anomaly_sea(g_obs: float, g_t: float, h_water_m: float, rounded: bool = True) -> float:
    dfa = free_air_anomaly(g_obs, g_t, 0.0)
    return dfa - bouguer_correction_sea(h_water_m, rounded)
```

---

## 7. 專案架構與執行驗證方式

### 7.1 資料夾結構

```text
homework7/
├── index.html                  ← GitHub Pages 可愛互動式網頁報告
├── REPORT.md                   ← 本合併報告（整合三個主要 md 檔）
├── README.md                   ← 原始專案總覽與執行說明
├── solution.md                 ← 原始詳細中文推導與解答
├── ANTIGRAVITY_PROMPT.md       ← Antigravity 驗收／重做提示詞
├── requirements.txt            ← 僅需 Python 3.9+ 標準庫
├── problem/
│   └── problem_8-2.md          ← 題目原文謄寫
├── data/
│   └── station.json            ← 測站輸入資料（可自行更換）
├── src/
│   └── gravity_anomaly.py      ← 主程式（含 --self-test）
├── notebooks/
│   └── gravity_anomaly.ipynb   ← Jupyter Notebook 逐步圖文解說
└── outputs/
    ├── results.json            ← 機器可讀 JSON 計算結果
    └── report.txt              ← 純文字報告
```

### 7.2 執行指令與驗證結果

```powershell
# 1. 驗證所有公式與 12 項檢查點
python src/gravity_anomaly.py --self-test
# 輸出：Self-test passed: 12 checks OK.

# 2. 執行計算並產生 outputs/results.json 與 outputs/report.txt
python src/gravity_anomaly.py

# 3. 使用自訂測站資料檔
python src/gravity_anomaly.py --data data/station.json --out outputs
```

> 若想以互動方式逐步檢視算式與中間變數，可開啟 [`notebooks/gravity_anomaly.ipynb`](notebooks/gravity_anomaly.ipynb)（需安裝 Jupyter）。

---

## 8. 資料來源與參考文獻

1. **老師講義（主要來源）**：課堂投影片「地球重力場」「重力場異常」「自由空間重力場異常」「自由空間校正 (FAC)」「布蓋重力場異常 (Bouguer gravity anomaly)」「On land / At sea」等，提供 1967 參考重力公式、`FAC = 0.308h`、`BC = 0.0419ρh`、`BC_s = -0.0687h_w` 及公式表。
2. **Wikipedia — Free-air gravity anomaly**：<https://en.wikipedia.org/wiki/Free-air_gravity_anomaly>
3. **Seequent / Oasis montaj — Free Air and Bouguer Anomaly**：<https://help.seequent.com/Oasismontaj/2023.2/Content/gxhelp/g/geosoft_gx_gravity_FreeAirandBouguerAnomaly.htm>
4. **Tulane University, EEENS 6340/4340 Homework I — Gravity and Gravity Anomalies**：<https://www2.tulane.edu/~sanelson/eens634/Hmwk1GravityAnomalies.pdf>
5. **SLB Glossary — Bouguer anomaly**：<https://glossary.slb.com/terms/b/bouguer_anomaly>
