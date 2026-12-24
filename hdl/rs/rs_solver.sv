// rs_solver.sv
//
// Key-equation solver: the regular array of 3T+1 cells for the reformulated
// Berlekamp-Massey algorithm, folded onto P cells of hardware. One iteration
// of the array is, for every cell i, with d0 the value in cell 0,
//
//     delta_i  <-  gamma delta_(i+1) + d0 theta_i
//     theta_i  <-  delta_(i+1)       when the iteration swaps
//
// and it swaps when d0 is not 0 and k is not negative. Then gamma <- d0 and
// k <- -k-1, and otherwise k <- k+1.
//
// The cells sit in two shift registers. Each clock works on the P cells at the
// bottom, puts the results in at the top and moves everything down by P places,
// so an iteration takes GROUPS = ceil((3T+1)/P) clocks and leaves the cells in
// their old places. The neighbour above the last cell is 0. The value d0 leaves
// the bottom of the register in the first clock of an iteration, so it is kept
// in a register for the clocks after it. With P = 3T+1 an iteration is one clock.
//
// After 2T iterations cells T..2T hold a multiple of the error locator and cells
// 0..T-1 the high part of the evaluator, times the same constant.
//
// From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
// Needs gf_mul.sv from hdl/gf. Synthesizable.

module rs_solver #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          T    = 2,
    parameter int          P    = 7           // cells of hardware, 1 <= P <= 3T+1
) (
    input  logic                    clk,
    input  logic                    rst,
    input  logic                    load,     // copy the syndromes and start
    input  logic [2*T-1:0][M-1:0]   synd,
    output logic                    done,     // one clock: the outputs are ready
    output logic [T:0][M-1:0]       loc,      // coefficients of the locator
    output logic [T-1:0][M-1:0]     high,     // coefficients of the high part
    output logic signed [$clog2(2*T+1):0] k   // 2T - 2L, with L the length
);

    localparam int GROUPS = (3 * T + P) / P;  // ceil((3T+1)/P)
    localparam int CELLS  = GROUPS * P;       // cells above 3T hold 0 throughout
    localparam int GW     = $clog2(GROUPS + 1);
    localparam int RW     = $clog2(2 * T + 1);

    logic [CELLS-1:0][M-1:0] delta, theta;
    logic [M-1:0]  gamma, d0_kept, d0;
    logic          swap_kept, swap;
    logic          busy;
    logic [GW-1:0] group;                     // which P cells are at the bottom
    logic [RW-1:0] round;                     // which iteration
    logic          first_group, last_group;

    assign first_group = group == '0;
    assign last_group  = group == GW'(GROUPS - 1);
    assign d0   = first_group ? delta[0] : d0_kept;
    assign swap = first_group ? (delta[0] != '0 && !k[$bits(k)-1]) : swap_kept;

    logic [P-1:0][M-1:0] delta_new, theta_new;
    for (genvar i = 0; i < P; i++) begin : g_cell
        logic [M-1:0] above, prod_g, prod_d;  // above = delta_(i+1) of this round
        if (i < P - 1) begin : g_inner
            assign above = delta[i + 1];
        end else if (GROUPS == 1) begin : g_end
            assign above = '0;
        end else begin : g_edge
            assign above = last_group ? '0 : delta[P];
        end
        gf_mul #(.M(M), .POLY(POLY)) u_g (.a(gamma), .b(above),    .c(prod_g));
        gf_mul #(.M(M), .POLY(POLY)) u_d (.a(d0),    .b(theta[i]), .c(prod_d));
        assign delta_new[i] = prod_g ^ prod_d;
        assign theta_new[i] = swap ? above : theta[i];
    end

    // The registers after a move down by P places, with the results on top.
    logic [CELLS-1:0][M-1:0] delta_moved, theta_moved;
    if (GROUPS == 1) begin : g_full
        assign delta_moved = delta_new;
        assign theta_moved = theta_new;
    end else begin : g_folded
        assign delta_moved = {delta_new, delta[CELLS-1:P]};
        assign theta_moved = {theta_new, theta[CELLS-1:P]};
    end

    logic [CELLS-1:0][M-1:0] start;           // S in cells 0..2T-1 and 1 in cell 3T
    always_comb begin
        start = '0;
        start[2*T-1:0] = synd;
        start[3*T] = M'(1);
    end

    always_ff @(posedge clk) begin
        done <= 1'b0;
        if (load) begin
            delta <= start;
            theta <= start;
            gamma <= M'(1);
            k     <= '0;
            group <= '0;
            round <= '0;
            busy  <= 1'b1;
        end else if (busy) begin
            delta <= delta_moved;
            theta <= theta_moved;
            if (first_group) begin
                d0_kept   <= d0;
                swap_kept <= swap;
            end
            if (last_group) begin
                group <= '0;
                round <= round + 1'b1;
                if (swap) begin
                    gamma <= d0;
                    k     <= -k - 1'b1;
                end else begin
                    k     <= k + 1'b1;
                end
                if (round == RW'(2 * T - 1)) begin
                    busy <= 1'b0;
                    done <= 1'b1;
                end
            end else begin
                group <= group + 1'b1;
            end
        end
        if (rst) begin
            busy <= 1'b0;
            done <= 1'b0;
        end
    end

    assign loc  = delta[2*T:T];
    assign high = delta[T-1:0];

endmodule
