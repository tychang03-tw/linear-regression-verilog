# Linear Regression module design

VLSI DSP 課程 Term Project：
以 Verilog 設計一個 **on-the-fly linear regression** 模組。資料一邊輸入、一邊計算，序列結束後固定 36 個 clock 輸出迴歸係數 $`\beta_1`$, $`\beta_0`$ 與 $`\mathrm{MSE}`$，全程**不使用 line buffer 或任何 memory**。在 Xilinx Kintex-7 上達到 **224.1 MHz、1220 slices、latency 約 161 ns**，輸出與 Python golden model **逐 bit 一致**。

## 設計重點

- **不需要存資料**：只累加 $`N`$, $`\sum x`$, $`\sum y`$, $`\sum x^2`$, $`\sum xy`$, $`\sum y^2`$ 六個量。$`\mathrm{MSE}`$ 用 normal equations 改寫成 look-ahead 形式 $`(C_{yy} - \beta_1 C_{xy})/N^2`$，不需要回頭讀取 $`x_i`$, $`y_i`$。
- **全 pipeline、支援 back-to-back**：每個 clock 都能接收一筆新資料，序列可以一個緊接著一個輸入（包含 $`N = 1`$），throughput 與序列長度無關。
- **只有 $`\beta_1`$ 用除法器**：除以 $`N`$ 與 $`N^2`$ 改成乘以查表得到的 $`\lceil 2^k/N\rceil`$，並以 Granlund–Montgomery 條件證明對**所有輸入**都與真正的除法 bit-exact。
- **以 DSP48 吸收 pipeline**：寬乘法後面接無 reset 的暫存器，讓 Vivado 搬進 DSP48 內部，critical path 最後落在 $`\beta_1`$ 除法器本身。

## 系統架構

<p align="center">
  <img src="img/block_diagram.jpg" alt="Linear Regression 硬體架構圖" width="800">
</p>

藍色為唯一保存狀態的累加器，橘色為除法與查表相關的級，括號內為各級的 cycle 數。

## 設計規格

| 項目 | 規格 |
| --- | --- |
| 輸入 | `x_in`、`y_in` 各 16-bit signed，`in_valid` 為 1 時有效，每個 clock 最多一筆 |
| 序列長度 $`N`$ | 1 ~ 256，`eos` 與序列最後一筆同時拉高 |
| 輸出 | `beta1`（Q17.16，33 bit）、`beta0`（Q33.16，49 bit）、`mse`（Q32.16，48 bit unsigned） |
| 輸出時機 | `eos` 之後固定 36 cycles，`out_valid` 拉高一拍 |
| 特殊情況 | $`D = 0`$（$`N = 1`$ 或 $`x`$ 全相同）時 $`\beta_1 = 0`$，此時 $`\beta_0 = \bar{y}`$、$`\mathrm{MSE} = \mathrm{var}(y)`$ |
| 參數 `BPS` | $`\beta_1`$ 除法器每級產生幾個商位元，預設 2 |
| 參數 `MP` | 每個寬乘法後的 pipeline 暫存器級數，預設 3 |
| Latency | $`14 + 32/\mathrm{BPS} + 2\cdot\mathrm{MP}`$ cycles（預設 36） |
| Memory | 無（Block RAM 0），$`1/N`$ 常數表以 LUT 實作，只存固定係數 |

## 演算法

1. **累加**
   每筆資料進來時累加 $`S_x = \sum x_i`$, $`S_y = \sum y_i`$, $`S_{xx} = \sum x_i^2`$, $`S_{xy} = \sum x_i y_i`$, $`S_{yy} = \sum y_i^2`$ 與筆數 $`N`$。序列結束後定義 $`C_{xy} = N S_{xy} - S_x S_y`$, $`D = N S_{xx} - S_x^2`$, $`C_{yy} = N S_{yy} - S_y^2`$，則

   ```math
   \beta_1 = \frac{C_{xy}}{D}, \qquad \beta_0 = \frac{S_y - \beta_1 S_x}{N}
   ```

2. **MSE 的 look-ahead 形式**
   最小平方解的殘差 $`e_i`$ 滿足 $`\sum e_i = 0`$, $`\sum x_i e_i = 0`$，因此 $`\sum e_i^2 = \sum y_i e_i`$，展開後得到

   ```math
   \mathrm{MSE} = \frac{1}{N}\sum_{i=1}^{N}(y_i - \beta_0 - \beta_1 x_i)^2 = \frac{C_{yy} - \beta_1 C_{xy}}{N^2}
   ```

   $`\mathrm{MSE}`$ 只需要最後的 $`\beta_1`$ 與累加值，這就是不需要 line buffer 的關鍵。

3. **$`\beta_1`$：pipelined 除法器**
   restoring division，32 個商位元、每級 2 個，共 16 級，每個 clock 可以開始一個新的除法。每個商位元只做一次減法，用借位判斷夠不夠減。由 Lagrange identity 可證明 $`\lvert\beta_1\rvert \le 65535`$，商不會溢位。

4. **除以 $`N`$, $`N^2`$：常數乘法**
   對 $`0 \le a < 2^W`$，若 $`m = \lceil 2^k/N\rceil`$ 且 $`0 \le mN - 2^k \le 2^{k-W}`$，則

   ```math
   \left\lfloor \frac{a\,m}{2^k} \right\rfloor = \left\lfloor \frac{a}{N} \right\rfloor
   ```

   取 $`k = W + 8`$ 即對 $`N = 1 \sim 256`$ 全部成立。除以 $`N^2`$ 拆成兩次除以 $`N`$（$`\lfloor\lfloor a/N\rfloor/N\rfloor = \lfloor a/N^2\rfloor`$），只需要一張 256 筆的表 $`T[N] = \lceil 2^{71}/N\rceil`$。

## 實作結果

Xilinx Kintex-7 **xc7k70tfbv676-2**，Vivado，synthesis 採 out-of-context，`BPS = 2`、`MP = 3`。

| 項目 | 結果 |
| --- | --- |
| Fmax | **224.1 MHz**（period 4.6 ns，WNS +0.137 ns） |
| Latency | **36 cycles ≈ 161 ns** |
| Slices | **1220** |
| LUT / FF | 3929 / 3047 |
| DSP48 / Block RAM | 63 / 0 |

<div align="center">

| Timing Summary | Utilization（Hierarchy） |
| :---: | :---: |
| <img src="img/timing.jpg" alt="Timing Summary" width="400"> | <img src="img/utilization.jpg" alt="Utilization" width="400"> |

</div>

- **Critical path** 位於 $`\beta_1`$ 除法器相鄰兩級之間（26 levels，4.435 ns），繞線延遲佔一半以上，原因是餘數與除數的 fanout 約 143。所有乘法器都不在 critical path 上。
- **面積**：$`\beta_1`$ 除法器佔 704 slices（約 58%），$`1/N`$ 常數表佔 159 slices。
- 題目指定的 Virtex-6 XC6VSX475T 只有 ISE 14.7 支援，因此改用同為 speed grade −2 的 Kintex-7。參考論文的數字為 238 MHz、484 slices、38 ns。

## 驗證

- **Golden model**：`scripts/golden.py` 用 Python 整數，照硬體的位寬與截斷方式計算標準答案，並用 `assert` 檢查所有位寬假設。
- **測試資料**：36 個序列、共 4067 筆，包含 $`N = 1`$, $`\beta_1 = 65535`$（理論上限）、$`x`$ 全相同、完美直線（$`\mathrm{MSE} = 0`$）、極值，以及 30 組隨機序列。一半 back-to-back 輸入，一半隨機插入空拍。
- **結果**：Vivado xsim 與 Icarus Verilog 皆 36 / 36 序列 bit-exact 正確。

<p align="center">
  <img src="img/sim_latency.jpg" alt="latency" width="420"><br>
  <img src="img/sim_pass.jpg" alt="PASS" width="420">
</p>

<p align="center">
  <img src="img/sim_wave.jpg" alt="模擬波形" width="800">
</p>

波形為 testbench 預設的 `BPS = 1`。黃線處 `out_valid` 拉高一拍，此時的 `beta1`、`beta0`、`mse` 即為該序列的結果；其餘時間輸出為 pipeline 的中間值，不需理會。

- **定點精度**（與浮點解比較）：$`\beta_1`$ 誤差小於 1 LSB（$`2^{-16}`$）；$`\beta_0`$ 與 $`\mathrm{MSE}`$ 的誤差來自 $`\beta_1`$ 的截斷，最大分別約 0.091 與 0.64%。

## 結論

- 透過 look-ahead 改寫，$`\mathrm{MSE}`$ 可以只靠六個累加量算出，設計完全不需要存放輸入序列。
- 把除以 $`N`$, $`N^2`$ 換成常數乘法，省下兩個除法器的面積與 latency；以數學條件逐一檢查 256 種 $`N`$，保證結果不變。
- 目前 Fmax、面積與 latency 的主要限制都在 $`\beta_1`$ 除法器，是下一步優化的方向（例如 radix-4 / SRT 除法器、降低除數 fanout）。

## 檔案說明

| 檔案 | 內容 |
| --- | --- |
| [`rtl/lin_reg.v`](rtl/lin_reg.v) | 頂層模組：累加器、各級 pipeline、$`\beta_1`$ 除法器、$`1/N`$ 乘法、輸出級 |
| [`rtl/udiv_pipe.v`](rtl/udiv_pipe.v) | 參數化 pipelined 無號除法器（restoring，每級 `BPS` 個商位元） |
| [`rtl/recip_rom.v`](rtl/recip_rom.v) | $`1/N`$ 常數表 $`T[N] = \lceil 2^{71}/N\rceil`$，由 `gen_recip.py` 產生，請勿手動修改 |
| [`tb/tb_lin_reg.v`](tb/tb_lin_reg.v) | self-checking testbench：送入 `stim.mem`，與 `gold.mem` 逐 bit 比對 |
| [`tb/stim.mem`](tb/stim.mem)、[`tb/gold.mem`](tb/gold.mem)、[`tb/tb_params.vh`](tb/tb_params.vh) | 測試輸入、標準答案、測資筆數（由 `golden.py` 產生） |
| [`scripts/float_check.py`](scripts/float_check.py) | 以浮點數驗證演算法改寫的正確性（與 `numpy.polyfit` 比較） |
| [`scripts/golden.py`](scripts/golden.py) | bit-accurate golden model 與測資產生器 |
| [`scripts/gen_recip.py`](scripts/gen_recip.py) | 證明 $`1/N`$ 常數乘法 bit-exact，並產生 `recip_rom.v` |

## 執行方式

1. **產生測資**（需要 Python 與 `numpy`，在專案根目錄執行）

   ```
   python scripts/golden.py tb
   ```

   預期輸出 `sequences: 36, samples: 4067`。修改 `gen_recip.py` 後才需要執行 `python scripts/gen_recip.py` 重新產生常數表。

2. **Vivado 模擬**
   - Design Sources：`rtl/` 的三個 `.v` 檔
   - Simulation Sources：`tb/` 的四個檔案（含 `.mem`、`.vh`，否則 `$readmemh` 找不到檔案）
   - Simulation top 設為 `tb_lin_reg`，執行 Behavioral Simulation 後按 **Run All**
   - Tcl Console 應顯示 `==== PASS : 36 sequences all correct ====`

   或使用 Icarus Verilog（在 `tb/` 目錄）：

   ```
   iverilog -g2005 -P tb_lin_reg.BPS=2 -o sim.vvp ../rtl/recip_rom.v ../rtl/udiv_pipe.v ../rtl/lin_reg.v tb_lin_reg.v
   vvp -n sim.vvp
   ```

3. **Vivado 實作**
   - 元件選 `xc7k70tfbv676-2`，Design Sources 同上，top 為 `lin_reg`
   - Settings → Synthesis → More Options 填入 `-mode out_of_context`
   - 新增 constraint：`create_clock -name clk -period 4.6 [get_ports clk]`
   - 執行 Implementation，Fmax $`= 1000 / (\text{period} - \text{WNS})`$ MHz，slices 見 Utilization

> 註：testbench 的 `BPS` 預設為 1，要模擬其他設定可修改 `tb/tb_lin_reg.v` 的 `parameter BPS`；實作時則修改 `rtl/lin_reg.v` 的 parameter 預設值。

## 作者

- 張茲逸｜中興大學 電機工程研究所
