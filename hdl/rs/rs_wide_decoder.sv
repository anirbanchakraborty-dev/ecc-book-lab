// rs_wide_decoder.sv
//
// Reed-Solomon decoder with three choices left open:
//
//     P     cells in the folded solver, 1 <= P <= 3T+1
//     W     symbols that go in and come out in one clock, a divisor of N
//     CUT   places of register rows inside the value units, see rs_divider.sv
//     FAST  1 for the solver of rs_fast_solver.sv, 0 for that of rs_solver.sv
//
// A word is N/W rows of W symbols, and in_data[0] is the symbol sent first. The
// input and output rules are those of rs_decoder.sv with "row" for "symbol":
// in_first marks the first row and in_last the last, in_valid may fall at any
// time, words may follow with no gap, and rows outside a word are ignored. The
// first row comes out LATENCY = 2N/W + O + 3 clocks after it went in when the
// input does not pause, with O = 2T ceil((3T+1)/P), whatever CUT and FAST are.
//
// The parameters must satisfy O + 3 <= N/W.
//
// The received rows wait in a ring of LATENCY rows. The write place moves on for
// every accepted row and goes back to the start of the word when a word begins
// again. The read place moves on for every row that leaves.
//
// A corrected symbol needs a position and a value. The search gives the position
// first and the value $countones(CUT) clocks later, and both go to the same entry
// of the list. The list is read after the verdict, so late values cost no latency.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.
// Needs the other files of hdl/rs and of hdl/gf that they name. Synthesizable.

module rs_wide_decoder #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          N    = 15,
    parameter int          T    = 2,
    parameter int          B    = 1,
    parameter int          P    = 7,
    parameter int          W    = 1,
    parameter logic [15:0] CUT  = 16'h0,
    parameter int          FAST = 0
) (
    input  logic                   clk,
    input  logic                   rst,
    input  logic                   in_valid,
    input  logic                   in_first,
    input  logic                   in_last,
    input  logic [W-1:0][M-1:0]    in_data,
    output logic                   out_valid,
    output logic                   out_first,
    output logic                   out_last,
    output logic [W-1:0][M-1:0]    out_data,
    output logic                   out_ok,
    output logic [$clog2(T+1)-1:0] out_count
);

    localparam int ROWS   = N / W;
    localparam int GROUPS = (3 * T + P) / P;
    localparam int RING   = 2 * ROWS + 2 * T * GROUPS + 3;   // rows of memory
    localparam int LATE   = $countones(CUT);
    localparam int CW     = $clog2(T + 1);
    localparam int IW     = (T > 1) ? $clog2(T) : 1;
    localparam int LW     = (W > 1) ? $clog2(W) : 1;
    localparam int AW     = $clog2(RING);

    if (ROWS * W != N) begin : g_uneven
        $error("W must divide N");
    end
    if (2 * T * GROUPS + 3 > ROWS || LATE + 1 > ROWS) begin : g_too_slow
        $error("the solver needs more clocks than one word lasts");
    end

    // Framing: which rows belong to a word, and which word is complete.
    logic         active, act, take, complete, ready;
    logic [M-1:0] idx, idx_now;

    assign act      = in_first || active;
    assign idx_now  = in_first ? '0 : idx;
    assign take     = in_valid && act;
    assign complete = take && in_last && idx_now == M'(ROWS - 1);

    always_ff @(posedge clk) begin
        if (in_valid) begin
            active <= act && !in_last && idx_now != M'(ROWS - 1);
            idx    <= idx_now + 1'b1;
        end
        ready <= complete;
        if (rst) begin
            active <= 1'b0;
            ready  <= 1'b0;
        end
    end

    // The three units of arithmetic.
    logic [2*T-1:0][M-1:0]         synd;
    logic                          solved;
    logic [T:0][M-1:0]             loc;
    logic [T-1:0][M-1:0]           high;
    logic signed [$clog2(2*T+1):0] k;
    logic [W-1:0]                  found;
    logic [M-1:0]                  row;
    logic [W-1:0][CW-1:0]          slot;
    logic [W-1:0][M-1:0]           value;
    logic                          last, ok;
    logic [CW-1:0]                 count;

    rs_wide_syndrome #(.M(M), .POLY(POLY), .T(T), .B(B), .W(W)) u_syndrome (
        .clk, .take, .first(in_first), .data(in_data), .synd);

    if (FAST != 0) begin : g_fast
        rs_fast_solver #(.M(M), .POLY(POLY), .T(T), .P(P)) u_solver (
            .clk, .rst, .load(ready), .synd, .done(solved), .loc, .high, .k);
    end else begin : g_plain
        rs_solver #(.M(M), .POLY(POLY), .T(T), .P(P)) u_solver (
            .clk, .rst, .load(ready), .synd, .done(solved), .loc, .high, .k);
    end

    rs_wide_search #(.M(M), .POLY(POLY), .N(N), .T(T), .B(B), .W(W), .CUT(CUT)) u_search (
        .clk, .rst, .load(solved), .loc, .high, .k,
        .found, .row, .slot, .value, .last, .ok, .count);

    // Received rows: a ring as long as the latency.
    logic [W*M-1:0] store [RING];
    logic [W*M-1:0] read_data;
    logic [AW-1:0]  word_start, write_next, write_at, write_step, read_at;
    logic           reading, releasing, read_last;
    logic [M-1:0]   release_idx;

    function automatic logic [AW-1:0] step(logic [AW-1:0] place);
        step = (place == AW'(RING - 1)) ? '0 : place + 1'b1;
    endfunction

    assign write_at   = in_first ? word_start : write_next;
    assign write_step = step(write_at);
    assign reading    = last || releasing;
    assign read_last  = releasing && !last && release_idx == M'(ROWS - 1);

    always_ff @(posedge clk) begin
        if (take) store[write_at] <= in_data;
        read_data <= store[read_at];
    end

    always_ff @(posedge clk) begin
        if (take)     write_next <= write_step;
        if (complete) word_start <= write_step;
        if (reading)  read_at    <= step(read_at);
        if (last)           release_idx <= M'(1);
        else if (releasing) release_idx <= release_idx + 1'b1;
        if (last)           releasing <= 1'b1;
        else if (read_last) releasing <= 1'b0;
        if (last) begin
            out_ok    <= ok;
            out_count <= ok ? count : '0;
        end
        out_valid <= reading;
        out_first <= last;
        out_last  <= read_last;
        if (rst) begin
            word_start <= '0;
            read_at    <= '0;
            releasing  <= 1'b0;
            out_valid  <= 1'b0;
            out_first  <= 1'b0;
            out_last   <= 1'b0;
        end
    end

    // Corrections: two lists of T entries, one filled by the search while the
    // release reads the other. An entry holds a row, a lane and a value.
    logic                     fill;           // the list that the search fills
    logic [1:0][T-1:0][M-1:0] list_row, list_value;
    logic [1:0][T-1:0][LW-1:0] list_lane;

    // The write of a value: the same lanes, slots and list, LATE clocks later.
    logic [LATE:0][W-1:0]          late_found;
    logic [LATE:0][W-1:0][CW-1:0]  late_slot;
    logic [LATE:0]                 late_fill;
    assign late_found[0] = found;
    assign late_slot[0]  = slot;
    assign late_fill[0]  = fill;
    for (genvar i = 0; i < LATE; i++) begin : g_late
        always_ff @(posedge clk) begin
            late_found[i + 1] <= late_found[i];
            late_slot[i + 1]  <= late_slot[i];
            late_fill[i + 1]  <= late_fill[i];
        end
    end

    always_ff @(posedge clk) begin
        for (int l = 0; l < W; l++) begin
            if (found[l]) begin
                list_row[fill][IW'(slot[l])]  <= row;
                list_lane[fill][IW'(slot[l])] <= LW'(l);
            end
            if (late_found[LATE][l])
                list_value[late_fill[LATE]][IW'(late_slot[LATE][l])] <= value[l];
        end
        if (last) fill <= !fill;
        if (rst)  fill <= 1'b0;
    end

    // The rows of a word leave in order, and every entry watches for its own.
    logic [M-1:0]        out_row;
    logic [W-1:0][M-1:0] change;
    always_ff @(posedge clk)
        if (last) out_row <= '0;
        else      out_row <= out_row + 1'b1;
    always_comb begin
        change = '0;
        for (int e = 0; e < T; e++)
            for (int l = 0; l < W; l++)
                if (out_valid && e < int'(out_count) && list_row[!fill][e] == out_row
                    && list_lane[!fill][e] == LW'(l))
                    change[l] = change[l] | list_value[!fill][e];
    end
    assign out_data = read_data ^ change;

endmodule
