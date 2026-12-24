// rs_space_formal.sv
//
// Two folded solvers side by side, with the same inputs in every clock:
// rs_solver.sv and the retimed rs_fast_solver.sv. The harness states that their
// registers and outputs agree in every clock after a first load, for any sequence
// of loads, resets and syndromes, and it says what the added registers hold.
//
// The first letter of a name says whose register it is, p for the plain solver
// and f for the fast one. The statements stand in a module of their own, because
// run_formal_rs_space.py joins the registers to its inputs after the solvers have
// been flattened.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.

module rs_space_formal #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          T    = 2,
    parameter int          P    = 3
) (
    input logic                  clk,
    input logic                  rst,
    input logic                  load,
    input logic [2*T-1:0][M-1:0] synd
);

    localparam int CELLS = ((3 * T + P) / P) * P;
    localparam int GW    = $clog2((3 * T + P) / P + 1);
    localparam int RW    = $clog2(2 * T + 1);
    localparam int KW    = $clog2(2 * T + 1) + 1;

    wire                  p_done, f_done;
    wire [T:0][M-1:0]     p_loc, f_loc;
    wire [T-1:0][M-1:0]   p_high, f_high;
    wire signed [KW-1:0]  p_k, f_k;

    rs_solver #(.M(M), .POLY(POLY), .T(T), .P(P)) plain (
        .clk, .rst, .load, .synd, .done(p_done), .loc(p_loc), .high(p_high), .k(p_k));
    rs_fast_solver #(.M(M), .POLY(POLY), .T(T), .P(P)) fast (
        .clk, .rst, .load, .synd, .done(f_done), .loc(f_loc), .high(f_high), .k(f_k));

    wire [CELLS*M-1:0] p_delta, f_delta, p_theta, f_theta;
    wire [M-1:0]       p_gamma, f_gamma, p_d0_kept, f_d0, f_d0_next;
    wire [GW-1:0]      p_group, f_group;
    wire [RW-1:0]      p_round, f_round;
    wire               p_busy, f_busy, p_swap_kept, f_swap, f_at_first, f_at_last;

    rs_space_checks #(.M(M), .T(T), .P(P)) checks (.*);

endmodule


(* keep_hierarchy *)
module rs_space_checks #(
    parameter int M = 4,
    parameter int T = 2,
    parameter int P = 3,
    localparam int GROUPS = (3 * T + P) / P,
    localparam int CELLS  = GROUPS * P,
    localparam int GW     = $clog2(GROUPS + 1),
    localparam int RW     = $clog2(2 * T + 1),
    localparam int KW     = $clog2(2 * T + 1) + 1
) (
    input logic                clk, rst, load,
    input logic                p_done, f_done,
    input logic [(T+1)*M-1:0]  p_loc, f_loc,
    input logic [T*M-1:0]      p_high, f_high,
    input logic [KW-1:0]       p_k, f_k,
    input logic [CELLS*M-1:0]  p_delta, f_delta, p_theta, f_theta,
    input logic [M-1:0]        p_gamma, f_gamma, p_d0_kept, f_d0, f_d0_next,
    input logic [GW-1:0]       p_group, f_group,
    input logic [RW-1:0]       p_round, f_round,
    input logic                p_busy, f_busy, p_swap_kept, f_swap, f_at_first, f_at_last
);

    logic begun = 1'b0;                       // the first clock is a reset
    logic loaded = 1'b0;                      // a word has been loaded
    always_ff @(posedge clk) begin
        begun <= 1'b1;
        if (load) loaded <= 1'b1;
    end
    always_comb if (!begun) assume (rst);

    logic [M-1:0] cell_0, next_0;             // cell 0 now, and that of the next iteration
    assign cell_0 = p_delta[M-1:0];
    assign next_0 = p_delta[(CELLS - int'(p_group) * P) * M +: M];

    always_comb if (begun) begin
        assert (p_busy == f_busy);
        assert (p_done == f_done);
        if (p_busy) assert (loaded);
        if (loaded) begin
            assert (p_loc == f_loc && p_high == f_high && p_k == f_k);
            assert (p_delta == f_delta);
            assert (p_theta == f_theta);
            assert (p_gamma == f_gamma);
            assert (p_group == f_group);
            assert (p_round == f_round);
            assert (p_group < GW'(GROUPS));
            assert (f_at_first == (p_group == '0));
            assert (f_at_last == (p_group == GW'(GROUPS - 1)));
            if (p_busy && p_group == '0) begin
                assert (f_d0 == cell_0);
                assert (f_swap == (cell_0 != '0 && !p_k[KW-1]));
            end
            if (p_busy && p_group != '0) begin
                assert (f_d0 == p_d0_kept);
                assert (f_swap == p_swap_kept);
                assert (f_d0_next == next_0);
            end
        end
    end

endmodule
