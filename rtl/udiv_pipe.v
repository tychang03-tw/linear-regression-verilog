`timescale 1ns/1ps
// ============================================================================
// udiv_pipe : fully pipelined unsigned restoring divider
//   quotient = dividend / divisor   (QW quotient bits, truncated)
//   - BPS quotient bits are produced per pipeline stage
//     -> latency = QW/BPS clock cycles, throughput = 1 division / cycle
//   - Pre-condition (no overflow): (dividend >> QW) < divisor
//     The caller guarantees this from the value range analysis.
//   - side_in is carried along with the data (same latency) so the caller
//     does not need extra delay lines.
// ============================================================================
module udiv_pipe #(
    parameter DW  = 64,   // dividend width
    parameter VW  = 48,   // divisor width
    parameter QW  = 32,   // quotient width (must be a multiple of BPS)
    parameter BPS = 1,    // quotient bits per pipeline stage
    parameter SW  = 1     // side-band width
)(
    input  wire          clk,
    input  wire          rst_n,
    input  wire          in_valid,
    input  wire [DW-1:0] dividend,
    input  wire [VW-1:0] divisor,
    input  wire [SW-1:0] side_in,
    output wire          out_valid,
    output wire [QW-1:0] quotient,
    output wire [SW-1:0] side_out
);
    localparam NS = QW / BPS;   // number of pipeline stages

    // flat buses: slice s = input of stage s, slice NS = final output
    wire [(NS+1)*VW-1:0] r_bus;   // partial remainder
    wire [(NS+1)*QW-1:0] lq_bus;  // remaining dividend bits (MSBs) / quotient bits (LSBs)
    wire [(NS+1)*VW-1:0] d_bus;   // divisor
    wire [(NS+1)*SW-1:0] s_bus;   // side-band
    wire [NS:0]          v_bus;   // valid

    wire [DW-1:0] hi = dividend >> QW;

    assign r_bus [VW-1:0] = hi[VW-1:0];
    assign lq_bus[QW-1:0] = dividend[QW-1:0];
    assign d_bus [VW-1:0] = divisor;
    assign s_bus [SW-1:0] = side_in;
    assign v_bus [0]      = in_valid;

    genvar s;
    generate
        for (s = 0; s < NS; s = s + 1) begin : g_stage
            wire [VW-1:0] r_i  = r_bus [s*VW +: VW];
            wire [QW-1:0] lq_i = lq_bus[s*QW +: QW];
            wire [VW-1:0] d_i  = d_bus [s*VW +: VW];

            reg  [VW-1:0] r_c;
            reg  [QW-1:0] lq_c;
            reg  [VW:0]   t;
            reg  [VW+1:0] diff;
            integer k;

            // One subtraction per quotient bit: diff = t - d.
            // The borrow (diff MSB) tells whether d fits, so no separate
            // comparator is needed -> one carry chain per bit instead of two.
            // If d fits, diff < d < 2^VW, so diff[VW-1:0] is the new remainder.
            always @* begin
                r_c  = r_i;
                lq_c = lq_i;
                t    = {(VW+1){1'b0}};
                diff = {(VW+2){1'b0}};
                for (k = 0; k < BPS; k = k + 1) begin
                    t    = {r_c, lq_c[QW-1]};              // shift in next dividend bit
                    diff = {1'b0, t} - {2'b00, d_i};
                    if (!diff[VW+1]) begin                 // no borrow: t >= d
                        r_c  = diff[VW-1:0];
                        lq_c = {lq_c[QW-2:0], 1'b1};
                    end else begin                         // borrow: keep t
                        r_c  = t[VW-1:0];
                        lq_c = {lq_c[QW-2:0], 1'b0};
                    end
                end
            end

            reg          v_q;
            reg [VW-1:0] r_q, d_q;
            reg [QW-1:0] lq_q;
            reg [SW-1:0] s_q;

            always @(posedge clk or negedge rst_n) begin
                if (!rst_n) v_q <= 1'b0;
                else        v_q <= v_bus[s];
            end

            // data registers without reset -> smaller / SRL friendly
            always @(posedge clk) begin
                r_q  <= r_c;
                lq_q <= lq_c;
                d_q  <= d_i;
                s_q  <= s_bus[s*SW +: SW];
            end

            assign r_bus [(s+1)*VW +: VW] = r_q;
            assign lq_bus[(s+1)*QW +: QW] = lq_q;
            assign d_bus [(s+1)*VW +: VW] = d_q;
            assign s_bus [(s+1)*SW +: SW] = s_q;
            assign v_bus [s+1]            = v_q;
        end
    endgenerate

    assign out_valid = v_bus[NS];
    assign quotient  = lq_bus[NS*QW +: QW];
    assign side_out  = s_bus [NS*SW +: SW];

endmodule
