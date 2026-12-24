// rs_decoder.sv
//
// Reed-Solomon decoder for words of N symbols of M bits that corrects up to T
// wrong symbols. One symbol a clock goes in and one a clock comes out. A word
// that the decoder cannot correct comes out as it arrived, with out_ok low.
//
// Input rules. in_first marks symbol N-1, which is sent first, and in_last marks
// symbol 0. in_valid may fall at any time, and the next word may follow with no
// gap. A word counts when in_last comes with symbol number N after in_first. A
// word that is cut short, runs on or is started again is dropped, and symbols
// outside a word are ignored. rst is synchronous and drops everything inside.
//
// Output rules. The N symbols of a word leave in N clocks without a pause.
// out_ok and out_count hold still during those clocks. Without pauses at the
// input the first symbol comes out LATENCY = 2N + O + 3 clocks after it went in,
// where O = 2T ceil((3T+1)/P) is the solver's time. With pauses the count runs
// from the last symbol, and the first one comes out N + O + 4 clocks after that.
//
// The parameters must satisfy O + 3 <= N. The solver is then free when the next
// word needs it, and three words of memory are enough.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
// Needs the other files of hdl/rs and of hdl/gf that they name. Synthesizable.

module rs_decoder #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          N    = 15,
    parameter int          T    = 2,
    parameter int          B    = 1,
    parameter int          P    = 7
) (
    input  logic                   clk,
    input  logic                   rst,
    input  logic                   in_valid,
    input  logic                   in_first,
    input  logic                   in_last,
    input  logic [M-1:0]           in_data,
    output logic                   out_valid,
    output logic                   out_first,
    output logic                   out_last,
    output logic [M-1:0]           out_data,
    output logic                   out_ok,    // the word is a codeword now
    output logic [$clog2(T+1)-1:0] out_count  // symbols changed in the word
);

    localparam int CW = $clog2(T + 1);
    localparam int IW = (T > 1) ? $clog2(T) : 1;
    localparam int AW = $clog2(3 * N);

    if (2 * T * ((3 * T + P) / P) + 3 > N) begin : g_too_slow
        $error("the solver needs more clocks than one word lasts");
    end

    // Framing: which symbols belong to a word, and which word is complete.
    logic         active, act, take, complete, ready;
    logic [M-1:0] idx, idx_now;               // 0 for the first symbol of a word

    assign act      = in_first || active;
    assign idx_now  = in_first ? '0 : idx;
    assign take     = in_valid && act;
    assign complete = take && in_last && idx_now == M'(N - 1);

    always_ff @(posedge clk) begin
        if (in_valid) begin
            active <= act && !in_last && idx_now != M'(N - 1);
            idx    <= idx_now + 1'b1;
        end
        ready <= complete;                    // the syndromes stand for one clock
        if (rst) begin
            active <= 1'b0;
            ready  <= 1'b0;
        end
    end

    // The three units of arithmetic.
    logic [2*T-1:0][M-1:0]    synd;
    logic                     solved;
    logic [T:0][M-1:0]        loc;
    logic [T-1:0][M-1:0]      high;
    logic signed [$clog2(2*T+1):0] k;
    logic                     found, last, ok;
    logic [M-1:0]             pos, value;
    logic [CW-1:0]            count;

    rs_syndrome #(.M(M), .POLY(POLY), .T(T), .B(B)) u_syndrome (
        .clk, .take, .first(in_first), .data(in_data), .synd);

    rs_solver #(.M(M), .POLY(POLY), .T(T), .P(P)) u_solver (
        .clk, .rst, .load(ready), .synd, .done(solved), .loc, .high, .k);

    rs_search #(.M(M), .POLY(POLY), .N(N), .T(T), .B(B)) u_search (
        .clk, .rst, .load(solved), .loc, .high, .k,
        .found, .pos, .value, .last, .ok, .count);

    // Received symbols: three words of memory, used in turn.
    logic [M-1:0]  store [3 * N];
    logic [M-1:0]  read_data;
    logic [AW-1:0] write_base, read_base;
    logic [M-1:0]  release_idx, read_idx;
    logic          releasing;

    function automatic logic [AW-1:0] next_base(logic [AW-1:0] base);
        next_base = (base == AW'(2 * N)) ? '0 : base + AW'(N);
    endfunction

    assign read_idx = last ? '0 : release_idx;

    logic [AW-1:0] write_at, read_at;
    assign write_at = write_base + AW'(idx_now);
    assign read_at  = read_base + AW'(read_idx);

    always_ff @(posedge clk) begin
        if (take) store[write_at] <= in_data;
        read_data <= store[read_at];
    end

    // Release: the verdict starts it, and it runs for N clocks.
    logic read_last;
    assign read_last = releasing && !last && release_idx == M'(N - 1);

    always_ff @(posedge clk) begin
        if (complete) write_base <= next_base(write_base);
        if (read_last) read_base <= next_base(read_base);
        if (last)           release_idx <= M'(1);
        else if (releasing) release_idx <= release_idx + 1'b1;
        if (last)           releasing <= 1'b1;
        else if (read_last) releasing <= 1'b0;
        if (last) begin
            out_ok    <= ok;
            out_count <= ok ? count : '0;
        end
        out_valid <= last || releasing;
        out_first <= last;
        out_last  <= read_last;
        if (rst) begin
            write_base <= '0;
            read_base  <= '0;
            releasing  <= 1'b0;
            out_valid  <= 1'b0;
            out_first  <= 1'b0;
            out_last   <= 1'b0;
        end
    end

    // Corrections: two lists of T entries. The search fills one while the
    // release empties the other, and both run from position N-1 down to 0.
    logic [1:0][T-1:0][M-1:0] list_pos, list_value;
    logic                     fill;           // the list that the search fills
    logic [IW-1:0]            in_list;        // the entry to write next
    logic [CW-1:0]            taken;          // corrections already used
    logic [M-1:0]             out_pos;        // position of the symbol going out
    logic                     hit;

    assign hit = out_valid && out_ok && taken != out_count
                 && list_pos[!fill][IW'(taken)] == out_pos;
    assign out_data = read_data ^ (hit ? list_value[!fill][IW'(taken)] : '0);

    always_ff @(posedge clk) begin
        if (found) begin
            list_pos[fill][in_list]   <= pos;
            list_value[fill][in_list] <= value;
            in_list <= in_list + 1'b1;
        end
        if (last) begin
            fill    <= !fill;
            in_list <= '0;
            taken   <= '0;
            out_pos <= M'(N - 1);
        end else if (out_valid) begin
            out_pos <= out_pos - 1'b1;
            if (hit) taken <= taken + 1'b1;
        end
        if (rst) begin
            fill    <= 1'b0;
            in_list <= '0;
        end
    end

endmodule
