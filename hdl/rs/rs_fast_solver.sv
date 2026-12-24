// rs_fast_solver.sv
//
// The folded solver of rs_solver.sv with the same ports, the same number of
// clocks and the same results, and with less logic in front of its multipliers.
//
// In rs_solver.sv the first clock of an iteration takes the value d0 straight
// from cell 0, tests it against 0 and decides whether to swap, and the later
// clocks use a stored copy, so a choice between the two stands before every
// multiplier that takes d0, and the test before every swap. Cell 0 of the next iteration is however already computed in the
// first clock of this one, because the cells come in order from the bottom. Here
// that value is caught in d0_next as it is made. In the last clock of the
// iteration d0_next becomes d0 and the swap is decided from it, together with
// the new k. In the next iteration d0 and swap then come from registers in every
// clock.
//
// The trick needs the first clock of an iteration to come before the last one,
// so GROUPS = ceil((3T+1)/P) must be at least 2. With one group rs_solver.sv has
// no choice in front of its multipliers to begin with.
//
// From "Lab: Decoder Design Space" in Error Correction Coding.
// Needs gf_mul.sv from hdl/gf. Synthesizable.

module rs_fast_solver #(
    parameter int          M    = 4,
    parameter logic [63:0] POLY = 64'h13,
    parameter int          T    = 2,
    parameter int          P    = 3
) (
    input  logic                    clk,
    input  logic                    rst,
    input  logic                    load,
    input  logic [2*T-1:0][M-1:0]   synd,
    output logic                    done,
    output logic [T:0][M-1:0]       loc,
    output logic [T-1:0][M-1:0]     high,
    output logic signed [$clog2(2*T+1):0] k
);

    localparam int GROUPS = (3 * T + P) / P;
    localparam int CELLS  = GROUPS * P;
    localparam int GW     = $clog2(GROUPS + 1);
    localparam int RW     = $clog2(2 * T + 1);

    if (GROUPS < 2) begin : g_one_group
        $error("rs_fast_solver needs at least two groups, use rs_solver");
    end

    logic [CELLS-1:0][M-1:0] delta, theta;
    logic [M-1:0]  gamma, d0, d0_next;
    logic          swap, busy, at_first, at_last;
    logic [GW-1:0] group;
    logic [RW-1:0] round;

    logic [P-1:0][M-1:0] delta_new, theta_new;
    for (genvar i = 0; i < P; i++) begin : g_cell
        logic [M-1:0] above, prod_g, prod_d;
        if (i < P - 1) begin : g_inner
            assign above = delta[i + 1];
        end else begin : g_edge
            assign above = delta[P] & {M{!at_last}};
        end
        gf_mul #(.M(M), .POLY(POLY)) u_g (.a(gamma), .b(above),    .c(prod_g));
        gf_mul #(.M(M), .POLY(POLY)) u_d (.a(d0),    .b(theta[i]), .c(prod_d));
        assign delta_new[i] = prod_g ^ prod_d;
        assign theta_new[i] = swap ? above : theta[i];
    end

    logic signed [$bits(k)-1:0] k_new;        // -k-1 has every bit of k inverted
    assign k_new = swap ? ~k : k + 1'b1;

    logic [CELLS-1:0][M-1:0] start;
    always_comb begin
        start = '0;
        start[2*T-1:0] = synd;
        start[3*T] = M'(1);
    end

    always_ff @(posedge clk) begin
        done <= 1'b0;
        if (load) begin
            delta    <= start;
            theta    <= start;
            gamma    <= M'(1);
            k        <= '0;
            d0       <= synd[0];
            swap     <= synd[0] != '0;
            group    <= '0;
            at_first <= 1'b1;
            at_last  <= 1'b0;
            round    <= '0;
            busy     <= 1'b1;
        end else if (busy) begin
            delta    <= {delta_new, delta[CELLS-1:P]};
            theta    <= {theta_new, theta[CELLS-1:P]};
            at_first <= at_last;
            at_last  <= group == GW'(GROUPS - 2);
            if (at_first) d0_next <= delta_new[0];
            if (at_last) begin
                group <= '0;
                round <= round + 1'b1;
                k     <= k_new;
                d0    <= d0_next;
                swap  <= d0_next != '0 && !k_new[$bits(k)-1];
                if (swap) gamma <= d0;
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
