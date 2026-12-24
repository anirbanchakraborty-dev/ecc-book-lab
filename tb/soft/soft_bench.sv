// soft_bench.sv
//
// Compares the four circuits of hdl/soft/ with vectors that run_soft.py computes
// with its Python models. The three files are read from the working folder. Each
// line holds the inputs of one clock and the outputs expected after it.
//
//     sorter.hex    start, reliability, position | full, held_r, held_i
//     patterns.hex  start, syndrome, columns     | Gray pattern, syndrome,
//                                                  counting pattern, syndrome, last
//     combiner.hex  first, received, stored      | combined

module soft_bench;
    localparam int SORTER = 6400, PATTERNS = 8500, COMBINER = 1024;

    logic clk = 1'b0;
    logic [44:0] sorter_v   [SORTER];
    logic [65:0] patterns_v [PATTERNS];
    logic [14:0] combiner_v [COMBINER];

    logic            s_start;
    logic [3:0]      s_r, s_i, s_full;
    logic [3:0][3:0] s_held_r, s_held_i;
    logic [35:0]     s_want, s_mask;

    logic            p_start, g_last, c_last;
    logic [7:0]      p_in, g_syn, c_syn;
    logic [3:0][7:0] p_col;
    logic [3:0]      g_pat, c_pat;
    logic [24:0]     p_want;

    logic              a_first;
    logic signed [3:0] a_received;
    logic signed [4:0] a_stored, a_combined, a_want;

    int wrong_sorter = 0, wrong_gray = 0, wrong_count = 0, wrong_combiner = 0;

    least_reliable u_sorter (.clk, .start(s_start), .reliability(s_r), .position(s_i),
                             .full(s_full), .held_r(s_held_r), .held_i(s_held_i));
    gray_syndrome  u_gray   (.clk, .start(p_start), .syndrome_in(p_in), .column(p_col),
                             .pattern(g_pat), .syndrome(g_syn), .last(g_last));
    count_syndrome u_count  (.clk, .start(p_start), .syndrome_in(p_in), .column(p_col),
                             .pattern(c_pat), .syndrome(c_syn), .last(c_last));
    saturating_combiner u_combiner (.first(a_first), .received(a_received),
                                    .stored(a_stored), .combined(a_combined));

    task automatic tick();
        #1 clk = 1'b1;
        #1 clk = 1'b0;
    endtask

    initial begin
        $readmemh("sorter.hex", sorter_v);
        $readmemh("patterns.hex", patterns_v);
        $readmemh("combiner.hex", combiner_v);

        for (int k = 0; k < SORTER; k++) begin
            {s_start, s_r, s_i, s_want} = sorter_v[k];
            tick();
            // an empty cell may hold anything
            for (int j = 0; j < 4; j++) begin
                s_mask[32 + j]      = 1'b1;
                s_mask[16 + 4*j +: 4] = {4{s_want[32 + j]}};
                s_mask[4*j +: 4]      = {4{s_want[32 + j]}};
            end
            if ((({s_full, s_held_r, s_held_i} ^ s_want) & s_mask) != '0) wrong_sorter++;
        end

        for (int k = 0; k < PATTERNS; k++) begin
            {p_start, p_in, p_col, p_want} = patterns_v[k];
            tick();
            if ({g_pat, g_syn, g_last} != {p_want[24:13], p_want[0]}) wrong_gray++;
            if ({c_pat, c_syn, c_last} != p_want[12:0]) wrong_count++;
        end

        for (int k = 0; k < COMBINER; k++) begin
            {a_first, a_received, a_stored, a_want} = combiner_v[k];
            #1;
            if (a_combined != a_want) wrong_combiner++;
        end

        $display("sorter_clocks %0d wrong_sorter %0d", SORTER, wrong_sorter);
        $display("pattern_clocks %0d wrong_gray %0d wrong_count %0d", PATTERNS, wrong_gray, wrong_count);
        $display("combiner_cases %0d wrong_combiner %0d", COMBINER, wrong_combiner);
        $finish;
    end
endmodule
