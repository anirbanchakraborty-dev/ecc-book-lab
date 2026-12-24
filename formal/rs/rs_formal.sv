// rs_formal.sv
//
// Properties of the Reed-Solomon decoder for SymbiYosys. Each module is the top
// of some tasks of run_formal_rs.py. The inputs are free in every clock, except
// that the timing tasks begin with one clock of reset, so a proof covers every
// order of symbols, pauses, marks and later resets.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.

// When a word comes out, when nothing does, and where its symbols wait.
//
// The reference looks back over the last N symbols that were valid instead of
// counting them: the word that ends now is whole when the oldest of the N carries
// in_first, the newest carries in_last, and no other mark lies between them. A
// line of flip-flops then carries that event to the clock in which the word must
// start to leave.
//
// The runner joins write, write_at and read_at to the wires of the decoder that
// drive its memory. Whole words must go to the three parts of the memory in turn,
// each symbol must be read from the part and the place where it was written, one
// clock before it leaves, and no write may reach a symbol that is still unread.
module rs_timing_formal #(
    parameter int P = 7
) (
    input logic       clk,
    input logic       rst,
    input logic       in_valid, in_first, in_last,
    input logic [3:0] in_data
);
    localparam int N    = 15;
    localparam int WAIT = N + 4 * ((6 + P) / P) + 4;   // last symbol in, first out

    logic       out_valid, out_first, out_last, out_ok;
    logic [3:0] out_data;
    logic [1:0] out_count;
    rs_decoder #(.P(P)) dut (.*);

    logic       write;                                 // joined to the decoder
    logic [5:0] write_at, read_at;

    logic [N-2:0] firsts, lasts;                       // marks of older symbols
    logic         whole;
    assign whole = in_valid && in_last && !in_first
                   && firsts == {1'b1, {(N - 2){1'b0}}} && lasts == '0;

    logic [WAIT+N-2:0] due;                            // due[c]: a word ended c+1 clocks ago
    logic              started = 1'b0;
    logic              read_end;                       // the last symbol of a word is read
    assign read_end = due[WAIT+N-3];

    logic [5:0] write_part, read_part;                 // 0, N or 2N
    logic [3:0] place, place_now;                      // symbols written since in_first
    logic [1:0] inside_now;                            // whole words not yet read to the end
    assign place_now = in_first ? 4'd0 : place;

    always_ff @(posedge clk) begin
        started <= 1'b1;
        if (in_valid) begin
            firsts <= {firsts[N-3:0], in_first};
            lasts  <= {lasts[N-3:0], in_last};
            place  <= place_now + 4'd1;
        end
        due <= {due[WAIT+N-3:0], whole};
        if (whole)    write_part <= (write_part == 6'(2 * N)) ? '0 : write_part + 6'(N);
        if (read_end) read_part  <= (read_part == 6'(2 * N)) ? '0 : read_part + 6'(N);
        inside_now <= inside_now + 2'(whole) - 2'(read_end);
        if (rst) begin
            firsts     <= '0;
            lasts      <= '0;
            due        <= '0;
            write_part <= '0;
            read_part  <= '0;
            inside_now <= '0;
        end
    end

    // With three whole words inside, the word that is arriving is written over the
    // oldest of them. is_read[j]: symbol j of that word is read now or was before.
    logic [N-1:0] is_read;
    logic         reached;
    assign reached = 1'(is_read >> place_now);         // the place now written
    for (genvar j = 0; j < N; j++) begin : g_read
        assign is_read[j] = |due[WAIT+N-3:WAIT-2+j];
        always_ff @(posedge clk)
            if (started && due[WAIT-2+j]) assert (read_at == read_part + 6'(j));
    end

    always_comb if (!started) assume (rst);
    always_ff @(posedge clk) if (started) begin
        a_valid: assert (out_valid == |due[WAIT+N-2:WAIT-1]);
        a_first: assert (out_first == due[WAIT-1]);
        a_last:  assert (out_last  == due[WAIT+N-2]);
        if (write && !rst) begin
            a_write: assert (write_at == write_part + 6'(place_now));
            if (inside_now == 2'd3) a_late: assert (reached);
        end
        c_word: cover (out_last);
        c_full: cover (write && inside_now == 2'd3);
    end
endmodule

// The syndromes are linear in the received word: from the first symbol of a word
// on, the syndromes of a sum are the sum of the syndromes. A codeword has
// syndromes 0, so the syndromes of a received word depend on its errors alone.
module rs_linear_formal #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          T    = 2,
    parameter int          B    = 1
) (
    input logic         clk, take, first,
    input logic [M-1:0] u, v
);
    logic [2*T-1:0][M-1:0] su, sv, sw;
    rs_syndrome #(.M(M), .POLY(POLY), .T(T), .B(B)) a (.clk, .take, .first, .data(u),     .synd(su));
    rs_syndrome #(.M(M), .POLY(POLY), .T(T), .B(B)) b (.clk, .take, .first, .data(v),     .synd(sv));
    rs_syndrome #(.M(M), .POLY(POLY), .T(T), .B(B)) c (.clk, .take, .first, .data(u ^ v), .synd(sw));

    logic seen = 1'b0;
    always_ff @(posedge clk) begin
        if (take && first) seen <= 1'b1;
        if (seen) a_sum: assert (sw == (su ^ sv));
    end
endmodule
