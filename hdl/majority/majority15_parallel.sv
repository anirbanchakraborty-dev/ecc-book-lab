// majority15_parallel.sv
//
// Parallel one-step majority-logic decoder of the (15,7) code whose checks are
// the fifteen lines of EG(2,4) that miss the origin. Check s is the parity of
// the positions s, s+1, s+3 and s+7 modulo 15. Position i lies on the checks
// i, i-1, i-3 and i-7, and it is inverted when more than two of those four fail.
//
// The decoder is combinational. It corrects every pattern of up to two errors.
//
// From "Majority Logic and Finite-Geometry Codes" in Error Correction Coding.
// Needs vote4.sv. Synthesizable.

module majority15_parallel (
    input  logic [14:0] word,    // received word, position i in bit i
    output logic [14:0] fixed    // the word after one vote on every position
);

    logic [14:0] fails;          // fails[s] is 1 when check s has odd parity
    logic [14:0] flip;           // flip[i] is the verdict of the vote on position i

    for (genvar s = 0; s < 15; s++) begin : g_check
        assign fails[s] = word[s] ^ word[(s + 1) % 15] ^ word[(s + 3) % 15] ^ word[(s + 7) % 15];
    end

    for (genvar i = 0; i < 15; i++) begin : g_vote
        vote4 u_vote (
            .a   ({fails[(i + 8) % 15], fails[(i + 12) % 15], fails[(i + 14) % 15], fails[i]}),
            .more(flip[i])
        );
    end

    assign fixed = word ^ flip;

endmodule
