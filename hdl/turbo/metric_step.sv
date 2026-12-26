// metric_step.sv
//
// From "Project: A Max-Log-MAP SISO Decoder" in Error Correction Coding.
// Synthesizable and purely combinational.
//
// One step of the state metrics of the eight-state LTE code, forward or backward. State s holds the
// register bits s1 s2 s3 with the newest first. A step with message bit u feeds w = u + s2 + s3 into
// the registers, sends the parity bit z = w + s1 + s3 and leads to the state w s1 s2. A branch adds v
// when u is 0 and q when z is 0. All sums wrap at W bits, and the sign of the wrapped difference
// chooses the larger of two sums, which is right while the true difference fits in W bits.

module metric_step #(
    parameter int V        = 8,
    parameter int Q        = 6,
    parameter int W        = 11,
    parameter bit BACKWARD = 1'b0
) (
    input  logic signed [V-1:0]      v,
    input  logic signed [Q-1:0]      q,
    input  logic        [7:0][W-1:0] from,
    output logic        [7:0][W-1:0] to
);

  // the branch metrics, at the address {u, z}
  logic [3:0][W-1:0] gamma;
  assign gamma[0] = W'(v) + W'(q);
  assign gamma[1] = W'(v);
  assign gamma[2] = W'(q);
  assign gamma[3] = '0;

  logic [7:0][1:0][W-1:0] path;
  logic [7:0][W-1:0]      difference;

  for (genvar s = 0; s < 8; s++) begin : state
    for (genvar b = 0; b < 2; b++) begin : branch
      // forward, b is the bit s3 that the step dropped, and backward it is the message bit
      localparam int S1 = BACKWARD ? s / 4 : s / 2 % 2;
      localparam int S2 = BACKWARD ? s / 2 % 2 : s % 2;
      localparam int S3 = BACKWARD ? s % 2 : b;
      localparam int N  = BACKWARD ? (b + S2 + S3) % 2 : s / 4;
      localparam int U  = (N + S2 + S3) % 2;
      localparam int Z  = (N + S1 + S3) % 2;
      localparam int OTHER = BACKWARD ? 4 * N + 2 * S1 + S2 : 4 * S1 + 2 * S2 + S3;

      assign path[s][b] = from[OTHER] + gamma[2 * U + Z];
    end

    assign difference[s] = path[s][0] - path[s][1];
    assign to[s] = difference[s][W-1] ? path[s][1] : path[s][0];
  end

endmodule
