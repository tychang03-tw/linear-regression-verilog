# Linear Regression module design

VLSI DSP 課程 Term Project：用 Verilog 設計一個硬體模組，輸入一串資料點 $`(x_i, y_i)`$，算出最適合的直線 $`Y = \beta_0 + \beta_1 X`$ 和誤差 $`\mathrm{MSE}`$。

題目限制**不能用任何 memory 存資料**，所以資料只能看一次：每進來一筆就處理掉，序列結束後直接輸出答案。

## 結果一覽

| 項目 | 結果 |
| --- | --- |
| 最高頻率 Fmax | **224.1 MHz**（Xilinx Kintex-7） |
| 延遲 latency | 序列結束後 **36 個 clock（約 161 ns）** 輸出 |
| 面積 | **1220 slices**，不使用 Block RAM |
| 正確性 | 36 組測資與 Python golden model **逐 bit 完全一致** |

## 系統架構

<p align="center">
  <img src="img/block_diagram.jpg" alt="Linear Regression 硬體架構圖" width="800">
</p>

資料進來時先累加；序列結束後先算出 $`\beta_1`$，再同時計算 $`\beta_0`$ 與 $`\mathrm{MSE}`$。整條路徑都是 pipeline，每個 clock 都能接收新資料，下一個序列可以緊接著輸入。

## 核心想法

### 1. 只累加 6 個數，不存資料

題目給的公式：

$$
\beta_1 = \frac{N\sum x_i y_i - \sum x_i \sum y_i}{N\sum x_i^2 - \left(\sum x_i\right)^2}, \qquad
\beta_0 = \frac{\sum y_i - \beta_1 \sum x_i}{N}
$$

裡面只用到 $`N`$、$`\sum x`$、$`\sum y`$、$`\sum x^2`$、$`\sum xy`$ 這幾個總和。資料進來時一邊累加，序列結束時就有足夠的資訊，不必把資料存下來。

### 2. MSE 改寫成不用回頭看資料

題目的 MSE 公式需要每一筆 $`x_i`$、$`y_i`$，而且要等 $`\beta_0`$、$`\beta_1`$ 算完才能算，照公式做就必須把整串資料存起來：

$$
\mathrm{MSE} = \frac{1}{N}\sum_{i=1}^{N}\left(y_i - \beta_0 - \beta_1 x_i\right)^2
$$

利用最小平方法的性質展開後，可以改寫成只用總和的形式（多累加一個 $`\sum y^2`$）：

$$
\mathrm{MSE} = \frac{\left(N\sum y_i^2 - (\sum y_i)^2\right) - \beta_1\left(N\sum x_i y_i - \sum x_i \sum y_i\right)}{N^2}
$$

這是整個設計能不存資料的關鍵。

### 3. 除以 N 改成乘法

公式裡有三個除法：除以分母（算 $`\beta_1`$）、除以 $`N`$（算 $`\beta_0`$）、除以 $`N^2`$（算 $`\mathrm{MSE}`$）。硬體除法器又大又慢，但 $`N`$ 只有 1～256 這 256 種可能，所以：

- 只有 $`\beta_1`$ 用真正的 pipelined 除法器。
- 除以 $`N`$、$`N^2`$ 改成「乘以預先算好的 $`1/N`$」，數值存成一張固定的常數表。
- 已用數學證明並逐一檢查所有 $`N`$，結果和真正的除法**完全相同**，沒有誤差。

## 實作結果

Xilinx Kintex-7（xc7k70tfbv676-2），Vivado。

<p align="center">
  <b>Timing Summary</b><br>
  <img src="img/timing.jpg" alt="Timing Summary" width="800">
</p>

<p align="center">
  <b>Utilization（Hierarchy）</b><br>
  <img src="img/utilization.jpg" alt="Utilization" width="800">
</p>

- clock period 4.6 ns 時 WNS +0.137 ns，Fmax = 1000 / (4.6 − 0.137) ≈ **224.1 MHz**。
- 最慢的路徑（critical path）在 $`\beta_1`$ 除法器內部，除法器也佔了約 58% 的面積，是之後優化的主要方向。
- 使用 LUT 3929、FF 3047、DSP48 63 個、Block RAM 0 個。

## 驗證

- 用 Python 寫一個和硬體位寬、截斷方式完全相同的 golden model，產生標準答案。
- 36 組測資共 4067 筆，包含極端情況：$`N = 1`$、斜率最大、$`x`$ 全部相同、完美直線、極大極小值，以及 30 組隨機資料；並混合連續輸入和中間有空拍的輸入。
- Vivado 模擬 36 / 36 組全部正確。

<p align="center">
  <img src="img/sim_latency.jpg" alt="latency" width="420"><br>
  <img src="img/sim_pass.jpg" alt="PASS" width="420">
</p>

<p align="center">
  <img src="img/sim_wave.jpg" alt="模擬波形" width="800">
</p>

黃線處 `out_valid` 拉高一拍，此時的 `beta1`、`beta0`、`mse` 就是該序列的答案。

## 輸入輸出規格

| 訊號 | 說明 |
| --- | --- |
| `x_in`、`y_in` | 16-bit 有號整數，`in_valid` 為 1 時有效 |
| `eos` | 與序列最後一筆一起拉高，序列長度 $`N`$ = 1～256 |
| `beta1` | 33 bit，其中 16 bit 小數 |
| `beta0` | 49 bit，其中 16 bit 小數 |
| `mse` | 48 bit 無號數，其中 16 bit 小數 |
| `out_valid` | 輸出有效時拉高一拍 |

## 檔案說明

| 檔案 | 內容 |
| --- | --- |
| [`rtl/lin_reg.v`](rtl/lin_reg.v) | 頂層模組 |
| [`rtl/udiv_pipe.v`](rtl/udiv_pipe.v) | pipelined 除法器（算 $`\beta_1`$） |
| [`rtl/recip_rom.v`](rtl/recip_rom.v) | $`1/N`$ 常數表，由 `gen_recip.py` 產生，請勿手動修改 |
| [`tb/tb_lin_reg.v`](tb/tb_lin_reg.v) | testbench：送入測資，自動和標準答案比對 |
| [`tb/stim.mem`](tb/stim.mem)、[`tb/gold.mem`](tb/gold.mem)、[`tb/tb_params.vh`](tb/tb_params.vh) | 測試輸入、標準答案、測資筆數（由 `golden.py` 產生） |
| [`scripts/float_check.py`](scripts/float_check.py) | 用浮點數確認 MSE 改寫公式正確 |
| [`scripts/golden.py`](scripts/golden.py) | golden model 與測資產生器 |
| [`scripts/gen_recip.py`](scripts/gen_recip.py) | 檢查 $`1/N`$ 乘法對所有 $`N`$ 都正確，並產生 `recip_rom.v` |

## 執行方式

1. **產生測資**（需要 Python 與 `numpy`，在專案根目錄執行）

   ```
   python scripts/golden.py tb
   ```

   預期輸出 `sequences: 36, samples: 4067`。

2. **Vivado 模擬**
   - Design Sources：`rtl/` 的三個 `.v` 檔
   - Simulation Sources：`tb/` 的四個檔案（`.mem`、`.vh` 也要加，否則讀不到測資）
   - Simulation top 設為 `tb_lin_reg`，執行 Behavioral Simulation 後按 **Run All**
   - Tcl Console 應顯示 `==== PASS : 36 sequences all correct ====`

3. **Vivado 實作**
   - 元件選 `xc7k70tfbv676-2`，Design Sources 同上，top 為 `lin_reg`
   - Settings → Synthesis → More Options 填入 `-mode out_of_context`
   - 新增 constraint：`create_clock -name clk -period 4.6 [get_ports clk]`
   - 執行 Implementation，從 Timing Summary 和 Utilization 讀取結果

**可調參數**（在 `rtl/lin_reg.v` 修改）：
- `BPS`：除法器每級算幾個 bit，預設 2。越大級數越少、latency 越短，但每級較慢。
- `MP`：乘法器後的 pipeline 級數，預設 3。

latency = 14 + 32/BPS + 2·MP 個 clock。testbench 預設 `BPS = 1`（latency 52），可在 `tb/tb_lin_reg.v` 修改。

## 作者

- 張茲逸｜中興大學 電機工程研究所
