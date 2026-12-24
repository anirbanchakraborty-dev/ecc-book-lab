// chase_decoder.sv
//
// Chase-II decoder of the extended (32, 21) BCH code with minimum distance 6.
//
// A word is 32 received values on 32 clocks in a row, `in_first` high with the
// first. Values are 5-bit two's complement, positive for a bit 0, and -16 is read
// as -15. The coefficient of the highest power is first and the overall parity
// bit is last. The next word may follow at once or after any number of clocks,
// but `in_first` must not rise inside a word.
//
// The decoder tests the 2^P patterns on the P least reliable positions, one per
// clock, in Gray order. The first decided bit leaves 38 + 2^P clocks after the
// first received value entered, and the other 31 follow in the same order.
// `out_ok` is high when at least one pattern led to a codeword. When none did,
// the hard decisions leave unchanged with `out_ok` low.
//
// From "Project: A Chase Decoder" in Error Correction Coding.
// Needs the gf folder, soft/least_reliable.sv, soft/gray_syndrome.sv and the
// other files of the chase folder. Synthesizable.

module chase_decoder #(
    parameter int P = 3                       // least reliable positions, 1 to 4
) (
    input  logic              clk,
    input  logic              rst,            // synchronous
    input  logic              in_first,
    input  logic signed [4:0] in_value,
    output logic              out_valid,
    output logic              out_first,
    output logic              out_last,
    output logic              out_bit,
    output logic              out_ok
);
    localparam int RW = 4;
    localparam int DW = $clog2((P + 2) * 15 + 1);

    if (P < 1 || P > 4) begin : g_range
        $error("P must be 1 to 4: a longer search would outlive the word memory");
    end

    // Reception: labels, hard decision, reliability, syndrome, sorter, memories.

    logic          in_active, in_last, word_ready, bank;
    logic [4:0]    in_x;
    logic          in_z;
    logic [RW-1:0] in_r;
    logic [10:0]   in_syndrome;

    locator_sequence u_in_labels (
        .clk, .rst, .first(in_first), .active(in_active), .last(in_last), .x(in_x));

    always_comb begin
        in_z = in_value[4];
        if (in_value == 5'b10000) in_r = 4'd15;                   // -16 saturates
        else                      in_r = in_z ? 4'(-in_value) : in_value[3:0];
    end

    syndrome_extended u_syndrome (
        .clk, .first(in_first), .last(in_last), .z(in_z), .syndrome(in_syndrome));

    logic [P-1:0]         sort_full;
    logic [P-1:0][RW-1:0] sort_r;
    logic [P-1:0][4:0]    sort_x;

    least_reliable #(.P(P), .RW(RW), .IW(5)) u_sorter (
        .clk, .start(in_first), .reliability(in_r), .position(in_x),
        .full(sort_full), .held_r(sort_r), .held_i(sort_x));

    always_ff @(posedge clk) begin
        if (rst) begin
            word_ready <= 1'b0;
            bank       <= 1'b0;
        end else begin
            word_ready <= in_last;                 // the clock after the last value
            bank       <= bank ^ in_last;          // the bank of the next word
        end
    end

    // The least reliable positions stay here while the next word is sorted.

    logic [P-1:0][RW-1:0] cell_r;
    logic [P-1:0][4:0]    cell_x;

    always_ff @(posedge clk)
        if (word_ready) begin
            cell_r <= sort_r;
            cell_x <= sort_x;
        end

    // Patterns: one column {1, X, X^3} per position, one pattern per clock.

    logic [P-1:0][10:0] column;
    logic [P-1:0]       pattern, pattern_1, pattern_2;
    logic [10:0]        trial;
    logic               last_pattern;

    for (genvar j = 0; j < P; j++) begin : g_column
        logic [4:0] square, cube;
        gf_sqr #(.M(5), .POLY(64'h25)) u_square (.a(cell_x[j]), .c(square));
        gf_mul #(.M(5), .POLY(64'h25)) u_cube   (.a(square), .b(cell_x[j]), .c(cube));
        assign column[j] = {1'b1, cell_x[j], cube};
    end

    gray_syndrome #(.P(P), .M(11)) u_patterns (
        .clk, .start(word_ready), .syndrome_in(in_syndrome), .column,
        .pattern, .syndrome(trial), .last(last_pattern));

    // Hard decoder, two clocks. The pattern travels beside it.

    logic       found, flip1, flip2;
    logic [4:0] x1, x2;

    two_error_decoder u_hard (
        .clk, .syndrome(trial), .found, .flip1, .flip2, .x1, .x2);

    always_ff @(posedge clk) begin
        pattern_1 <= pattern;
        pattern_2 <= pattern_1;
    end

    // Discrepancy, with the reliabilities of the corrected positions read from
    // the memory in the clock in which their labels appear. An idle write would do
    // no harm to this memory, since the search reads the other bank. The write
    // enable saves the energy. The memory of the hard decisions below needs it.

    logic [1:0][RW-1:0] read_r;
    logic [P-1:0]       pattern_3;
    logic               found_3, flip1_3, flip2_3;
    logic [4:0]         x1_3, x2_3;
    logic [DW-1:0]      weight_next, weight_3;

    word_memory #(.WIDTH(RW), .READS(2)) u_reliabilities (
        .clk, .write(in_active), .write_at({bank, in_x}), .write_data(in_r),
        .read_at({{!bank, x2}, {!bank, x1}}), .read_data(read_r));

    flip_weight #(.P(P), .RW(RW)) u_weight (
        .pattern(pattern_2), .cell_r, .flip1, .flip2,
        .r1(read_r[0]), .r2(read_r[1]), .weight(weight_next));

    always_ff @(posedge clk) begin
        found_3   <= found;
        pattern_3 <= pattern_2;
        flip1_3   <= flip1;
        flip2_3   <= flip2;
        x1_3      <= x1;
        x2_3      <= x2;
        weight_3  <= weight_next;
    end

    // Control: `first_s[k]` marks the empty pattern and `last_s[k]` the last one
    // after k more registers.

    logic       searching;
    logic [3:0] first_s;
    logic [4:0] last_s;

    always_ff @(posedge clk) begin
        if (rst) searching <= 1'b0;
        else     searching <= word_ready || (searching && !last_pattern);
    end

    assign last_s[0] = searching && last_pattern;

    always_ff @(posedge clk) begin
        if (rst) begin
            first_s     <= '0;
            last_s[4:1] <= '0;
        end else begin
            first_s     <= {first_s[2:0], word_ready};
            last_s[4:1] <= last_s[3:0];
        end
    end

    // Winner: the empty pattern always loads, and a later candidate replaces the
    // held one when there is none yet or when its weight is strictly smaller. If
    // no pattern succeeds, the empty one stays, and it flips nothing. After the
    // last pattern the generator holds, so the same candidate comes again and
    // cannot replace itself before the winner is copied. Once the next word is
    // complete it may load with that word's reliabilities, and the empty pattern
    // of that word then replaces it.

    logic          best_found, best_flip1, best_flip2;
    logic [P-1:0]  best_pattern;
    logic [4:0]    best_x1, best_x2;
    logic [DW-1:0] best_weight;

    always_ff @(posedge clk)
        if (first_s[3] || (found_3 && (!best_found || weight_3 < best_weight))) begin
            best_found   <= found_3;
            best_pattern <= pattern_3;
            best_flip1   <= flip1_3;
            best_flip2   <= flip2_3;
            best_x1      <= x1_3;
            best_x2      <= x2_3;
            best_weight  <= weight_3;
        end

    // Transmission: the flips of the winner are copied, and the hard decisions
    // are read again in the order in which they came.

    logic              send, send_active, send_last, send_bank, send_ok, send_z, flip;
    logic              send_flip1, send_flip2;
    logic [P-1:0]      send_pattern;
    logic [P-1:0][4:0] send_cell_x;
    logic [4:0]        send_x1, send_x2, send_x;

    always_ff @(posedge clk)
        if (last_s[4]) begin
            send_ok      <= best_found;
            send_pattern <= best_pattern;
            send_flip1   <= best_flip1;
            send_flip2   <= best_flip2;
            send_x1      <= best_x1;
            send_x2      <= best_x2;
            send_cell_x  <= cell_x;
            send_bank    <= !bank;
        end

    always_ff @(posedge clk)
        if (rst) send <= 1'b0;
        else     send <= last_s[4];

    locator_sequence u_out_labels (
        .clk, .rst, .first(send), .active(send_active), .last(send_last), .x(send_x));

    word_memory #(.WIDTH(1), .READS(1)) u_decisions (
        .clk, .write(in_active), .write_at({bank, in_x}), .write_data(in_z),
        .read_at({send_bank, send_x}), .read_data(send_z));

    always_comb begin
        flip = (send_flip1 && (send_x == send_x1)) || (send_flip2 && (send_x == send_x2));
        for (int j = 0; j < P; j++)
            flip = flip || (send_pattern[j] && (send_x == send_cell_x[j]));
    end

    always_ff @(posedge clk) begin
        if (rst) out_valid <= 1'b0;
        else     out_valid <= send_active;
        out_first <= send;
        out_last  <= send_last;
        out_bit   <= send_z ^ flip;
        out_ok    <= send_ok;
    end
endmodule
