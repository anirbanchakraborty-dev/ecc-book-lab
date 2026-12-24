// rs_search.sv
//
// Chien search and Forney's formula, one position a clock, from position N-1
// down to position 0, the order in which the symbols arrived. The register of
// a coefficient is multiplied by a constant in every clock, and the products
// are the terms of the polynomial at the position under test:
//
//     locator term j     register times alpha^j
//     high-part term j   register times alpha^(j+B+2T)
//
// The registers are loaded with the coefficient times the same constant to the
// power -N, which is 1 when N = 2^M - 1. In the clock after a position is
// tested, its three sums stand in registers, and the value of an error is
//
//     value = (sum of the high-part terms) / (sum of the odd locator terms).
//
// The verdict needs three things: k not negative, a locator whose degree is the
// length L = T - k/2, and as many zeros among the N positions as that degree.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
// Needs gf_pkg.sv, gf_cmul.sv, gf_sqr.sv, gf_mul.sv and gf_inv.sv from hdl/gf.
// Synthesizable.

module rs_search #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          N    = 15,         // symbols in a word, at most 2^M - 1
    parameter int          T    = 2,
    parameter int          B    = 1
) (
    input  logic                    clk,
    input  logic                    rst,
    input  logic                    load,     // the solver's outputs are ready
    input  logic [T:0][M-1:0]       loc,
    input  logic [T-1:0][M-1:0]     high,
    input  logic signed [$clog2(2*T+1):0] k,
    output logic                    found,    // an error at position pos
    output logic [M-1:0]            pos,
    output logic [M-1:0]            value,    // what to add to the symbol there
    output logic                    last,     // position 0: the verdict is out
    output logic                    ok,       // with last: the word is corrected
    output logic [$clog2(T+1)-1:0]  count     // with last: the zeros found
);

    localparam int Q  = (1 << M) - 1;
    localparam int CW = $clog2(T + 1);

    function automatic logic [63:0] power(int e);     // alpha^e, any sign of e
        power = gf_pkg::times_x_pow(64'd1, ((e % Q) + Q) % Q, M, POLY);
    endfunction

    // Locator terms.
    logic [T:0][M-1:0] lreg, lterm;
    for (genvar j = 0; j <= T; j++) begin : g_loc
        logic [M-1:0] lload;
        gf_cmul #(.M(M), .POLY(POLY), .G(power(-j * N))) u_load (.b(loc[j]),  .c(lload));
        gf_cmul #(.M(M), .POLY(POLY), .G(power(j)))      u_step (.b(lreg[j]), .c(lterm[j]));
        always_ff @(posedge clk) lreg[j] <= load ? lload : lterm[j];
    end

    // High-part terms, with the power of alpha in front of the formula folded in.
    logic [T-1:0][M-1:0] hreg, hterm;
    for (genvar j = 0; j < T; j++) begin : g_high
        logic [M-1:0] hload;
        gf_cmul #(.M(M), .POLY(POLY), .G(power(-(j + B + 2 * T) * N))) u_load (.b(high[j]), .c(hload));
        gf_cmul #(.M(M), .POLY(POLY), .G(power(j + B + 2 * T)))        u_step (.b(hreg[j]), .c(hterm[j]));
        always_ff @(posedge clk) hreg[j] <= load ? hload : hterm[j];
    end

    logic [M-1:0] even_sum, odd_sum, high_sum;
    always_comb begin
        even_sum = '0;
        odd_sum  = '0;
        high_sum = '0;
        for (int j = 0; j <= T; j++)
            if (j % 2 == 0) even_sum = even_sum ^ lterm[j];
            else            odd_sum  = odd_sum  ^ lterm[j];
        for (int j = 0; j < T; j++) high_sum = high_sum ^ hterm[j];
    end

    // The tests that need no search: L from k, and the degree of the locator.
    localparam int KW = $clog2(2 * T + 1) + 1;
    logic [KW-1:0] length;
    logic [CW-1:0] len;
    logic          early;
    assign length = KW'(T) - {k[KW-1], k[KW-1:1]};    // the shift halves k
    assign len    = CW'(length);
    always_comb begin
        early = !k[KW-1];
        for (int j = 0; j <= T; j++) begin
            if (j == int'(len) && loc[j] == '0) early = 1'b0;
            if (j >  int'(len) && loc[j] != '0) early = 1'b0;
        end
    end

    // Position counter and the registers between the sums and the division.
    logic          run, tested, zero, early_kept, count_full;
    logic [M-1:0]  at, odd_kept, high_kept;
    logic [CW-1:0] len_kept, so_far;

    always_ff @(posedge clk) begin
        if (load) begin
            run        <= 1'b1;
            at         <= M'(N - 1);
        end else if (run) begin
            run        <= at != '0;
            at         <= at - 1'b1;
        end
        tested   <= run;
        pos       <= at;
        zero      <= even_sum == odd_sum;
        odd_kept  <= odd_sum;
        high_kept <= high_sum;
        if (rst) begin
            run    <= 1'b0;
            tested <= 1'b0;
        end
    end

    // The next word may load while position 0 of this one is in the second
    // stage, so that stage has its own copy of the length and the early tests.
    logic [CW-1:0] len_next;
    logic          early_next;
    always_ff @(posedge clk) begin
        if (load) begin
            len_next   <= len;
            early_next <= early;
        end
        len_kept   <= len_next;
        early_kept <= early_next;
    end

    logic [M-1:0] inverse;
    gf_inv #(.M(M), .POLY(POLY)) u_inv (.a(odd_kept), .c(inverse));
    gf_mul #(.M(M), .POLY(POLY)) u_div (.a(high_kept), .b(inverse), .c(value));

    assign found = tested && zero && early_kept && !count_full;
    assign last  = tested && pos == '0;
    assign count = so_far + CW'(found);
    assign count_full = so_far == CW'(T);
    assign ok    = early_kept && count == len_kept;

    always_ff @(posedge clk)
        if (rst || last || !tested) so_far <= '0;
        else                        so_far <= count;

endmodule
