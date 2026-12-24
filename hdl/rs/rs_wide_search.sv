// rs_wide_search.sv
//
// Chien search and Forney's formula for W positions a clock. Row r of a word
// holds the positions N-1-rW down to N-1-rW-(W-1), one in each lane, in the order
// in which the symbols arrived. Every coefficient has one register, and lane l
// multiplies it by the constant that belongs to its position:
//
//     locator term j of lane l     register times alpha^(j (l+1))
//     high-part term j of lane l   register times alpha^((j+B+2T) (l+1))
//
// The product of the last lane is also the next value of the register. With W = 1
// this is the arrangement of rs_search.sv.
//
// Each lane has its own value unit, rs_divider.sv, with the register rows that CUT
// asks for. The verdict and the position of an error do not wait for the value:
// found, row, slot, last, ok and count belong to the row under test, and
// value belongs to the row that was under test $countones(CUT) clocks earlier.
// slot is the number of errors before this one in the word.
//
// The degree test uses the solver's outputs in the clock after load. They must
// stand for that clock too.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.
// Needs rs_divider.sv, and gf_pkg.sv, gf_cmul.sv, gf_sqr.sv and gf_mul.sv from
// hdl/gf. Synthesizable.

module rs_wide_search #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          N    = 15,         // symbols in a word, a multiple of W
    parameter int          T    = 2,
    parameter int          B    = 1,
    parameter int          W    = 1,
    parameter logic [15:0] CUT  = 16'h0
) (
    input  logic                    clk,
    input  logic                    rst,
    input  logic                    load,
    input  logic [T:0][M-1:0]       loc,
    input  logic [T-1:0][M-1:0]     high,
    input  logic signed [$clog2(2*T+1):0] k,
    output logic [W-1:0]            found,    // an error in this lane of the row
    output logic [M-1:0]            row,
    output logic [W-1:0][$clog2(T+1)-1:0] slot,
    output logic [W-1:0][M-1:0]     value,    // late by the number of register rows
    output logic                    last,     // the last row: the verdict is out
    output logic                    ok,
    output logic [$clog2(T+1)-1:0]  count
);

    localparam int Q    = (1 << M) - 1;
    localparam int CW   = $clog2(T + 1);
    localparam int KW   = $clog2(2 * T + 1) + 1;
    localparam int ROWS = N / W;

    function automatic logic [63:0] power(int e);     // alpha^e, any sign of e
        power = gf_pkg::times_x_pow(64'd1, ((e % Q) + Q) % Q, M, POLY);
    endfunction

    logic [T:0][M-1:0]          lreg;
    logic [T-1:0][M-1:0]        hreg;
    logic [W-1:0][T:0][M-1:0]   lterm;
    logic [W-1:0][T-1:0][M-1:0] hterm;

    for (genvar j = 0; j <= T; j++) begin : g_loc
        logic [M-1:0] lload;
        gf_cmul #(.M(M), .POLY(POLY), .G(power(-j * N))) u_load (.b(loc[j]), .c(lload));
        always_ff @(posedge clk) lreg[j] <= load ? lload : lterm[W-1][j];
        for (genvar l = 0; l < W; l++) begin : g_lane
            gf_cmul #(.M(M), .POLY(POLY), .G(power(j * (l + 1))))
                u_term (.b(lreg[j]), .c(lterm[l][j]));
        end
    end
    for (genvar j = 0; j < T; j++) begin : g_high
        logic [M-1:0] hload;
        gf_cmul #(.M(M), .POLY(POLY), .G(power(-(j + B + 2 * T) * N))) u_load (.b(high[j]), .c(hload));
        always_ff @(posedge clk) hreg[j] <= load ? hload : hterm[W-1][j];
        for (genvar l = 0; l < W; l++) begin : g_lane
            gf_cmul #(.M(M), .POLY(POLY), .G(power((j + B + 2 * T) * (l + 1))))
                u_term (.b(hreg[j]), .c(hterm[l][j]));
        end
    end

    // One row of sums, a zero test and a value unit in every lane.
    logic [W-1:0] zero;
    for (genvar l = 0; l < W; l++) begin : g_sum
        logic [M-1:0] even_sum, odd_sum, high_sum, odd_kept, high_kept;
        always_comb begin
            even_sum = '0;
            odd_sum  = '0;
            high_sum = '0;
            for (int j = 0; j <= T; j++)
                if (j % 2 == 0) even_sum = even_sum ^ lterm[l][j];
                else            odd_sum  = odd_sum  ^ lterm[l][j];
            for (int j = 0; j < T; j++) high_sum = high_sum ^ hterm[l][j];
        end
        always_ff @(posedge clk) begin
            zero[l]   <= even_sum == odd_sum;
            odd_kept  <= odd_sum;
            high_kept <= high_sum;
        end
        rs_divider #(.M(M), .POLY(POLY), .CUT(CUT)) u_value (
            .clk, .high(high_kept), .odd(odd_kept), .value(value[l]));
    end

    // The tests that need no search, in two clocks: the length L = T - k/2, then
    // the degree of the locator against it.
    logic          loaded, sign_kept, early, early_kept;
    logic [KW-1:0] length;
    logic [CW-1:0] len_next, len_kept;
    assign length = KW'(T) - {k[KW-1], k[KW-1:1]};    // the shift halves k
    always_comb begin
        early = !sign_kept;
        for (int j = 0; j <= T; j++) begin
            if (j == int'(len_next) && loc[j] == '0) early = 1'b0;
            if (j >  int'(len_next) && loc[j] != '0) early = 1'b0;
        end
    end
    always_ff @(posedge clk) begin
        loaded <= load;
        if (load) begin
            len_next  <= CW'(length);
            sign_kept <= k[KW-1];
        end
        if (loaded) begin                     // the last row of the word before
            len_kept   <= len_next;           // is under test in this clock
            early_kept <= early;
        end
    end

    // The row counter. final_row and at_end mark the last row one stage apart.
    logic         run, tested;
    logic [M-1:0] at;
    always_ff @(posedge clk) begin
        if (load) begin
            run <= 1'b1;
            at  <= '0;
        end else if (run) begin
            run <= at != M'(ROWS - 1);
            at  <= at + 1'b1;
        end
        tested <= run;
        row    <= at;
        last   <= run && at == M'(ROWS - 1);
        if (rst) begin
            run    <= 1'b0;
            tested <= 1'b0;
            last   <= 1'b0;
        end
    end

    // A locator that passes the early tests is not 0 and has degree at most T, so
    // it has at most T zeros and the slots cannot run past T-1.
    logic [CW-1:0] so_far;
    always_comb begin
        count = so_far;
        for (int l = 0; l < W; l++) begin
            found[l] = tested && zero[l] && early_kept;
            slot[l]  = count;
            count    = count + CW'(found[l]);
        end
    end
    assign ok = early_kept && count == len_kept;

    always_ff @(posedge clk)
        if (rst || last || !tested) so_far <= '0;
        else                        so_far <= count;

endmodule
