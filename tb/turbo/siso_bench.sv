// siso_bench.sv
//
// The bench of the SISO unit of "Project: A Max-Log-MAP SISO Decoder" in Error Correction Coding.
// run_siso.py writes the vectors from its Python model, compiles this file with Verilator and reads the
// result lines. Each vector holds the inputs of one clock and what the unit must show on the same
// clock, before the edge. ready, out_valid and out_last are compared on every clock, and the values
// where out_valid must be 1.

module siso_check #(
    parameter int V, parameter int Q, parameter int T, parameter int W, parameter int START,
    parameter int WINDOW, parameter int WINDOWS, parameter int LENGTH, parameter string FILE
) (
    input  logic clk,
    output logic done,
    output int   times,
    output int   values
);

  localparam int BITS = 10 + 2 * V + Q + 2 * T;
  logic [BITS-1:0] rows[LENGTH];
  int              at;
  logic            over;

  logic                reset, valid, ready, last, fresh, half, out_valid, out_last, out_bit;
  logic                check, ready_want, valid_want, last_want, bit_want;
  logic signed [V-1:0] v, out_e, e_want;
  logic signed [Q-1:0] q;
  logic [T-1:0]        tag, out_tag, tag_want;

  assign {check, reset, valid, last, fresh, half, v, q, tag,
          ready_want, valid_want, last_want, e_want, bit_want, tag_want} = rows[at];
  assign done = at == LENGTH - 1;

  siso_unit #(.V(V), .Q(Q), .T(T), .W(W), .START(START), .WINDOW(WINDOW), .WINDOWS(WINDOWS)) u_unit (
      .clk, .reset, .valid, .ready, .last, .fresh, .half, .v, .q, .tag,
      .out_valid, .out_last, .out_e, .out_bit, .out_tag);

  initial begin
    $readmemh(FILE, rows);
    over   = 1'b0;
    at     = 0;
    times  = 0;
    values = 0;
  end

  always @(posedge clk) begin
    if (check && !over) begin
      if (ready != ready_want || out_valid != valid_want || (valid_want && out_last != last_want))
        times <= times + 1;
      if (valid_want && (out_e != e_want || out_bit != bit_want || out_tag != tag_want))
        values <= values + 1;
    end
    // the last vector is compared once, while a longer stream goes on
    if (done) over <= 1'b1;
    else at <= at + 1;
  end

endmodule

module siso_bench;

  `include "lengths.svh"

  localparam int WIDTH = 11;
  localparam int FIRST = 344;

  logic clk = 1'b0;
  logic small_done, large_done, link_done;
  int   small_times, small_values, large_times, large_values, link_times, link_values;

  siso_check #(.V(4), .Q(3), .T(5), .W(7), .START(24), .WINDOW(4), .WINDOWS(5), .LENGTH(SMALL),
               .FILE("small.hex")) u_small (
      .clk, .done(small_done), .times(small_times), .values(small_values));
  siso_check #(.V(8), .Q(6), .T(13), .W(WIDTH), .START(FIRST), .WINDOW(32), .WINDOWS(192), .LENGTH(LARGE),
               .FILE("large.hex")) u_large (
      .clk, .done(large_done), .times(large_times), .values(large_values));
  siso_check #(.V(8), .Q(6), .T(13), .W(WIDTH), .START(FIRST), .WINDOW(32), .WINDOWS(192), .LENGTH(LINK),
               .FILE("link.hex")) u_link (
      .clk, .done(link_done), .times(link_times), .values(link_values));

  initial begin
    while (!(small_done && large_done && link_done)) begin
      #1 clk = 1'b1;
      #1 clk = 1'b0;
    end
    #1 clk = 1'b1;
    #1;
    $display("small_times %0d", small_times);
    $display("small_values %0d", small_values);
    $display("large_times %0d", large_times);
    $display("large_values %0d", large_values);
    $display("link_times %0d", link_times);
    $display("link_values %0d", link_values);
    $finish;
  end

endmodule
