`timescale 1ns/1ps
// ============================================================================
// lin_reg : on-the-fly linear regression  Y = b0 + b1*X
//
//  Input : 16-bit signed x, y, one sample per cycle when in_valid = 1.
//          eos = 1 together with the LAST sample of a sequence (N = 1..256).
//          A new sequence may start right on the next cycle (back-to-back).
//  Output: beta1 : Q17.16 signed (33 bit)
//          beta0 : Q33.16 signed (49 bit)
//          mse   : Q32.16 unsigned (48 bit)
//          out_valid is a 1-cycle pulse per sequence.
//
//  Reformulation (no line buffer):
//     accumulate  N, Sx, Sy, Sxx, Sxy, Syy
//     Cxy = N*Sxy - Sx*Sy
//     D   = N*Sxx - Sx^2
//     Cyy = N*Syy - Sy^2
//     b1  = Cxy / D
//     b0  = (Sy - b1*Sx) / N
//     MSE = (Cyy - b1*Cxy) / N^2        <- look-ahead form of eq.(4)
//
//  Only b1 uses a real divider (udiv_pipe). The divisions by N and N^2
//  are multiplications with a constant 1/N table (recip_rom), bit-exact.
//
//  Latency (eos sample -> out_valid) = 14 + 32/BPS + 2*MP cycles
//     MP=3 : BPS=1 : 52,  BPS=2 : 36,  BPS=4 : 28
//  BPS=2 is the default: best Fmax / latency trade-off on Kintex-7
//  (BPS=4 : the divider becomes the critical path)
// ============================================================================
module lin_reg #(
    parameter BPS = 2,         // divider quotient bits per pipeline stage (1, 2 or 4)
    parameter MP  = 3          // pipeline registers after each wide multiplier (>= 2)
)(
    input  wire               clk,
    input  wire               rst_n,
    input  wire               in_valid,
    input  wire signed [15:0] x_in,
    input  wire signed [15:0] y_in,
    input  wire               eos,
    output reg                out_valid,
    output reg  signed [32:0] beta1,
    output reg  signed [48:0] beta0,
    output reg         [47:0] mse
);

    // ------------------------------------------------------------------
    // Stage A : input register + products x^2, xy, y^2
    // ------------------------------------------------------------------
    reg               v_a, e_a;
    reg signed [15:0] x_a, y_a;
    reg signed [31:0] xx_a, xy_a, yy_a;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            v_a <= 1'b0;
            e_a <= 1'b0;
        end else begin
            v_a <= in_valid;
            e_a <= in_valid & eos;
        end
    end

    always @(posedge clk) begin
        x_a  <= x_in;
        y_a  <= y_in;
        xx_a <= x_in * x_in;
        xy_a <= x_in * y_in;
        yy_a <= y_in * y_in;
    end

    // ------------------------------------------------------------------
    // Stage B : accumulators (the only "memory" of the design)
    //   first_b = 1 -> the next valid sample starts a new sequence
    // ------------------------------------------------------------------
    reg               first_b, v_b;
    reg        [8:0]  n_b;                 // 1..256
    reg signed [24:0] sx_b, sy_b;          // |S| <= 2^23
    reg signed [39:0] sxx_b, sxy_b, syy_b; // |S| <= 2^38

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            first_b <= 1'b1;
            v_b     <= 1'b0;
            n_b     <= 9'd0;
            sx_b    <= 25'sd0;
            sy_b    <= 25'sd0;
            sxx_b   <= 40'sd0;
            sxy_b   <= 40'sd0;
            syy_b   <= 40'sd0;
        end else begin
            v_b <= v_a & e_a;              // sums are final in the next cycle
            if (v_a) begin
                first_b <= e_a;
                if (first_b) begin
                    n_b   <= 9'd1;
                    sx_b  <= x_a;
                    sy_b  <= y_a;
                    sxx_b <= xx_a;
                    sxy_b <= xy_a;
                    syy_b <= yy_a;
                end else begin
                    n_b   <= n_b + 9'd1;
                    sx_b  <= sx_b  + x_a;
                    sy_b  <= sy_b  + y_a;
                    sxx_b <= sxx_b + xx_a;
                    sxy_b <= sxy_b + xy_a;
                    syy_b <= syy_b + yy_a;
                end
            end
        end
    end

    // ------------------------------------------------------------------
    // Stage C1 ~ C3 : cross products  N*Sxy, N*Sxx, N*Syy (10x40),
    //                                 Sx*Sy, Sx^2, Sy^2  (25x25)
    //   Each product needs 2 cascaded DSP48s. C1 computes the products,
    //   C2 and C3 are extra pipeline registers that Vivado moves into the
    //   DSP48s (input / MREG / PREG), so the PCOUT->PCIN cascade is no
    //   longer one combinational step (was the critical path:
    //   sxy_b -> nsyy_c/PCIN).
    //   Data registers have no reset on purpose (see Stage G1).
    // ------------------------------------------------------------------
    wire signed [9:0] n_s = {1'b0, n_b};

    reg               v_c1, v_c2, v_c;
    reg        [8:0]  n_c1,  n_c2,  n_c;
    reg signed [24:0] sx_c1, sx_c2, sx_c;
    reg signed [24:0] sy_c1, sy_c2, sy_c;
    reg signed [49:0] nsxy_c1, nsxx_c1, nsyy_c1, sxsy_c1, sxsx_c1, sysy_c1;
    reg signed [49:0] nsxy_c2, nsxx_c2, nsyy_c2, sxsy_c2, sxsx_c2, sysy_c2;
    reg signed [49:0] nsxy_c,  nsxx_c,  nsyy_c,  sxsy_c,  sxsx_c,  sysy_c;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            v_c1 <= 1'b0;
            v_c2 <= 1'b0;
            v_c  <= 1'b0;
        end else begin
            v_c1 <= v_b;
            v_c2 <= v_c1;
            v_c  <= v_c2;
        end
    end

    always @(posedge clk) begin
        // C1 : products
        n_c1    <= n_b;
        sx_c1   <= sx_b;
        sy_c1   <= sy_b;
        nsxy_c1 <= n_s  * sxy_b;
        nsxx_c1 <= n_s  * sxx_b;
        nsyy_c1 <= n_s  * syy_b;
        sxsy_c1 <= sx_b * sy_b;
        sxsx_c1 <= sx_b * sx_b;
        sysy_c1 <= sy_b * sy_b;
        // C2 : pipeline (absorbed into DSP48)
        n_c2    <= n_c1;
        sx_c2   <= sx_c1;
        sy_c2   <= sy_c1;
        nsxy_c2 <= nsxy_c1;
        nsxx_c2 <= nsxx_c1;
        nsyy_c2 <= nsyy_c1;
        sxsy_c2 <= sxsy_c1;
        sxsx_c2 <= sxsx_c1;
        sysy_c2 <= sysy_c1;
        // C3 : pipeline (absorbed into DSP48), feeds Stage D
        n_c     <= n_c2;
        sx_c    <= sx_c2;
        sy_c    <= sy_c2;
        nsxy_c  <= nsxy_c2;
        nsxx_c  <= nsxx_c2;
        nsyy_c  <= nsyy_c2;
        sxsy_c  <= sxsy_c2;
        sxsx_c  <= sxsx_c2;
        sysy_c  <= sysy_c2;
    end

    // ------------------------------------------------------------------
    // Stage D : Cxy, D, Cyy
    // ------------------------------------------------------------------
    reg               v_d;
    reg        [8:0]  n_d;
    reg signed [24:0] sx_d, sy_d;
    reg signed [50:0] cxy_d, dd_d, cyy_d;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_d <= 1'b0;
        else        v_d <= v_c;
    end

    always @(posedge clk) begin
        n_d   <= n_c;
        sx_d  <= sx_c;
        sy_d  <= sy_c;
        cxy_d <= nsxy_c - sxsy_c;
        dd_d  <= nsxx_c - sxsx_c;   // >= 0 , < 2^47
        cyy_d <= nsyy_c - sysy_c;   // >= 0 , < 2^47
    end

    // ------------------------------------------------------------------
    // Stage E : prepare divider 1   b1 = (|Cxy| << 16) / D
    // ------------------------------------------------------------------
    localparam SW1 = 1 + 1 + 25 + 25 + 9 + 51 + 51;   // 163

    wire signed [50:0] abs_cxy = cxy_d[50] ? -cxy_d : cxy_d;

    reg            v_e;
    reg [63:0]     dvd1_e;
    reg [47:0]     dvs1_e;
    reg [SW1-1:0]  side1_e;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_e <= 1'b0;
        else        v_e <= v_d;
    end

    always @(posedge clk) begin
        dvd1_e  <= {abs_cxy[47:0], 16'd0};
        dvs1_e  <= dd_d[47:0];
        side1_e <= {(dd_d == 51'sd0), cxy_d[50], sx_d, sy_d, n_d, cxy_d, cyy_d};
    end

    wire           v_div1;
    wire [31:0]    q1;
    wire [SW1-1:0] side1_o;

    udiv_pipe #(.DW(64), .VW(48), .QW(32), .BPS(BPS), .SW(SW1)) u_div_b1 (
        .clk      (clk),
        .rst_n    (rst_n),
        .in_valid (v_e),
        .dividend (dvd1_e),
        .divisor  (dvs1_e),
        .side_in  (side1_e),
        .out_valid(v_div1),
        .quotient (q1),
        .side_out (side1_o)
    );

    wire               dz_o  = side1_o[162];
    wire               sg_o  = side1_o[161];
    wire signed [24:0] sx_o  = side1_o[160:136];
    wire signed [24:0] sy_o  = side1_o[135:111];
    wire        [8:0]  n_o   = side1_o[110:102];
    wire signed [50:0] cxy_o = side1_o[101:51];
    wire signed [50:0] cyy_o = side1_o[50:0];

    // ------------------------------------------------------------------
    // Stage F : sign of b1 ; D == 0  ->  b1 = 0
    // ------------------------------------------------------------------
    wire signed [32:0] q1_s = {1'b0, q1};

    reg               v_f;
    reg signed [32:0] b1_f;
    reg signed [24:0] sx_f, sy_f;
    reg        [8:0]  n_f;
    reg signed [50:0] cxy_f, cyy_f;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_f <= 1'b0;
        else        v_f <= v_div1;
    end

    always @(posedge clk) begin
        b1_f  <= dz_o ? 33'sd0 : (sg_o ? -q1_s : q1_s);
        sx_f  <= sx_o;
        sy_f  <= sy_o;
        n_f   <= n_o;
        cxy_f <= cxy_o;
        cyy_f <= cyy_o;
    end

    // ------------------------------------------------------------------
    // Stage G1 ~ G3 : pipelined products  b1*Sx (33x25) , b1*Cxy (33x51)
    //   b1*Cxy needs a cascade of several DSP48s. Three register levels
    //   after the product (G1, G2, G3) let Vivado move them into the DSP48
    //   pipeline (MREG / PREG / cascade) instead of one long combinational
    //   chain, which was the critical path (b1_f -> msenum_g).
    //   These data registers have no reset on purpose: DSP48 registers
    //   cannot absorb an asynchronous reset.
    //   b1*Cxy is kept modulo 2^66 (see Stage G).
    // ------------------------------------------------------------------
    reg               v_g1, v_g2, v_g3;
    reg signed [57:0] b1sx_g1,  b1sx_g2,  b1sx_g3;
    reg signed [65:0] b1cxy_g1, b1cxy_g2, b1cxy_g3;
    reg signed [24:0] sy_g1,  sy_g2,  sy_g3;
    reg signed [50:0] cyy_g1, cyy_g2, cyy_g3;
    reg        [8:0]  n_g1,   n_g2,   n_g3;
    reg signed [32:0] b1_g1,  b1_g2,  b1_g3;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            v_g1 <= 1'b0;
            v_g2 <= 1'b0;
            v_g3 <= 1'b0;
        end else begin
            v_g1 <= v_f;
            v_g2 <= v_g1;
            v_g3 <= v_g2;
        end
    end

    always @(posedge clk) begin
        // G1 : products
        b1sx_g1  <= b1_f * sx_f;
        b1cxy_g1 <= b1_f * cxy_f;
        sy_g1    <= sy_f;
        cyy_g1   <= cyy_f;
        n_g1     <= n_f;
        b1_g1    <= b1_f;
        // G2 : pipeline (absorbed into DSP48)
        b1sx_g2  <= b1sx_g1;
        b1cxy_g2 <= b1cxy_g1;
        sy_g2    <= sy_g1;
        cyy_g2   <= cyy_g1;
        n_g2     <= n_g1;
        b1_g2    <= b1_g1;
        // G3 : pipeline (absorbed into DSP48)
        b1sx_g3  <= b1sx_g2;
        b1cxy_g3 <= b1cxy_g2;
        sy_g3    <= sy_g2;
        cyy_g3   <= cyy_g2;
        n_g3     <= n_g2;
        b1_g3    <= b1_g2;
    end

    // ------------------------------------------------------------------
    // Stage G : numerators of b0 and MSE
    //   b0num  = (Sy << 16) - b1*Sx
    //   msenum = (Cyy << 16) - b1*Cxy   (0 <= msenum < 2^63, so a
    //            66-bit modular product/subtraction is exact)
    // ------------------------------------------------------------------
    wire signed [57:0] sy_sh  = $signed({sy_g3, 16'd0});
    wire signed [65:0] cyy_sh = $signed({cyy_g3[49:0], 16'd0});

    reg               v_g;
    reg signed [57:0] b0num_g;
    reg signed [65:0] msenum_g;
    reg        [8:0]  n_g;
    reg signed [32:0] b1_g;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_g <= 1'b0;
        else        v_g <= v_g3;
    end

    always @(posedge clk) begin
        b0num_g  <= sy_sh - b1sx_g3;
        msenum_g <= cyy_sh - b1cxy_g3;
        n_g      <= n_g3;
        b1_g     <= b1_g3;
    end

    // ------------------------------------------------------------------
    // Divisions by N and N^2 as multiplications (optimization B)
    //   N is only 1..256, so ceil(2^k / N) is read from a constant table
    //   (recip_rom, generated and proven exact by scripts/gen_recip.py):
    //     b0  = floor(|b0num| / N)  = (|b0num| * m65) >> 65   |b0num| < 2^57
    //     t   = floor(msenum / N)   = (msenum  * T  ) >> 71   msenum  < 2^63
    //     MSE = floor(t / N)        = (t       * m64) >> 64   t       < 2^56
    //   with T = ceil(2^71/N), m65 = ceil(T/2^6), m64 = ceil(T/2^7), and
    //   floor(floor(a/N)/N) = floor(a/N^2).  Results are bit-identical to
    //   true division.
    //
    //   Timing (cycle numbers after Stage H):
    //     H      : table read, |b0num|
    //     1      : t-product starts (MP stages), m65 / m64 computed
    //     2      : b0-product starts (MP stages)
    //     MP+1   : MSE-product starts (MP stages)
    //     2MP+1  : output register
    //   Every product is followed by MP registers so that Vivado can
    //   pipeline the DSP48 cascade.
    // ------------------------------------------------------------------

    // ---------------- Stage H : table read, |b0num|
    wire signed [57:0] abs_b0 = b0num_g[57] ? -b0num_g : b0num_g;
    wire        [71:0] rcp_h;                       // ceil(2^71 / N), registered in the ROM

    recip_rom u_rcp (
        .clk  (clk),
        .addr (n_g[7:0] - 8'd1),                    // N = 1..256 -> 0..255
        .data (rcp_h)
    );

    reg         v_h;
    reg  [56:0] a0_h;                               // |b0num|
    reg  [62:0] m_h;                                // msenum (>= 0)
    reg  [33:0] sb_h;                               // {sign of b0num, b1}

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_h <= 1'b0;
        else        v_h <= v_g;
    end

    always @(posedge clk) begin
        a0_h <= abs_b0[56:0];
        m_h  <= msenum_g[62:0];
        sb_h <= {b0num_g[57], b1_g};
    end

    // ---------------- Stage 1 : derived constants
    wire [72:0] rcp_p63  = {1'b0, rcp_h} + 73'd63;
    wire [72:0] rcp_p127 = {1'b0, rcp_h} + 73'd127;

    reg  [65:0] m65_1;                              // ceil(2^65 / N)
    reg  [64:0] m64_1;                              // ceil(2^64 / N)
    reg  [56:0] a0_1;

    always @(posedge clk) begin
        m65_1 <= rcp_p63[71:6];
        m64_1 <= rcp_p127[71:7];
        a0_1  <= a0_h;
    end

    // ---------------- pipelined products (no reset: DSP48 friendly)
    integer i;

    (* srl_style = "register" *) reg [134:0] pt [0:MP-1];   // msenum * T     (63 x 72)
    (* srl_style = "register" *) reg [122:0] pb [0:MP-1];   // |b0num| * m65  (57 x 66)
    (* srl_style = "register" *) reg [120:0] pm [0:MP-1];   // t * m64        (56 x 65)
    reg [64:0]  m64_d [0:MP-2];                     // m64 waits for t
    reg [47:0]  q0_d  [0:MP-2];                     // b0 waits for MSE
    reg [33:0]  sb_d  [0:2*MP-1];                   // {sign, b1} waits for MSE
    reg [2*MP-1:0] v_p;                             // valid along the products

    wire [55:0] t_q   = pt[MP-1][126:71];           // floor(msenum / N) < 2^56
    wire [47:0] b0_q  = pb[MP-1][112:65];           // floor(|b0num| / N) < 2^48
    wire [47:0] mse_q = pm[MP-1][111:64];           // floor(t / N)       < 2^48

    always @(posedge clk) begin
        pt[0]    <= m_h  * rcp_h;                   // starts at cycle 1
        pb[0]    <= a0_1 * m65_1;                   // starts at cycle 2
        pm[0]    <= t_q  * m64_d[MP-2];             // starts at cycle MP+1
        m64_d[0] <= m64_1;
        q0_d[0]  <= b0_q;
        sb_d[0]  <= sb_h;
        for (i = 1; i < MP; i = i + 1) begin
            pt[i] <= pt[i-1];
            pb[i] <= pb[i-1];
            pm[i] <= pm[i-1];
        end
        for (i = 1; i < MP-1; i = i + 1) begin
            m64_d[i] <= m64_d[i-1];
            q0_d[i]  <= q0_d[i-1];
        end
        for (i = 1; i < 2*MP; i = i + 1)
            sb_d[i] <= sb_d[i-1];
    end

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) v_p <= {(2*MP){1'b0}};
        else        v_p <= {v_p[2*MP-2:0], v_h};
    end

    // ------------------------------------------------------------------
    // Output stage
    // ------------------------------------------------------------------
    wire        [33:0] sb_o  = sb_d[2*MP-1];
    wire signed [48:0] q0_s  = {1'b0, q0_d[MP-2]};

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) out_valid <= 1'b0;
        else        out_valid <= v_p[2*MP-1];
    end

    always @(posedge clk) begin
        beta1 <= sb_o[32:0];
        beta0 <= sb_o[33] ? -q0_s : q0_s;
        mse   <= mse_q;
    end

endmodule
