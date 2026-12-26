// two_port_bank.sv
//
// From "Project: A Max-Log-MAP SISO Decoder" in Error Correction Coding.
// Synthesizable, with one clock and no reset.
//
// A memory of WORDS words of WIDTH bits with one address for writing and one for reading. Every clock
// reads a word into q, and a clock with write high also stores d. When both addresses are equal, the
// word read is the old one.

module two_port_bank #(
    parameter int WIDTH = 115,
    parameter int WORDS = 32,
    parameter int A     = $clog2(WORDS)
) (
    input  logic             clk,
    input  logic             write,
    input  logic [A-1:0]     write_address,
    input  logic [WIDTH-1:0] d,
    input  logic [A-1:0]     read_address,
    output logic [WIDTH-1:0] q
);

  logic [WIDTH-1:0] words[WORDS];

  always_ff @(posedge clk) begin
    if (write) words[write_address] <= d;
    q <= words[read_address];
  end

endmodule
