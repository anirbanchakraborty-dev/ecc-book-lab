// decision_bank.sv
//
// From "Survivor Memory and High-Speed Viterbi" in Error Correction Coding.
// Synthesizable, with one clock and no reset.
//
// One bank of the survivor memory: WORDS words of WIDTH bits behind one address. A clock with enable
// high reads the addressed word into q, and it also writes d there when write is high. The word read
// is then the old one.

module decision_bank #(
    parameter int WIDTH = 64,
    parameter int WORDS = 64,
    parameter int A     = $clog2(WORDS)
) (
    input  logic             clk,
    input  logic             enable,
    input  logic             write,
    input  logic [A-1:0]     address,
    input  logic [WIDTH-1:0] d,
    output logic [WIDTH-1:0] q
);

  logic [WIDTH-1:0] words[WORDS];

  always_ff @(posedge clk)
    if (enable) begin
      q <= words[address];
      if (write) words[address] <= d;
    end

endmodule
