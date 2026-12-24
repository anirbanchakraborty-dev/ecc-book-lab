// majority15_serial.sv
//
// Serial one-step majority-logic decoder of the same (15,7) code. The word is
// loaded into a register of fifteen flip-flops. In each later clock the four
// checks on position 0 vote on the bit at the end of the register, the corrected
// bit is fed back to the other end, and the register moves one place. Fifteen
// clocks after the load every position has been voted on once and is back in its
// own place.
//
// From "Majority Logic and Finite-Geometry Codes" in Error Correction Coding.
// Needs vote4.sv. Synthesizable.

module majority15_serial (
    input  logic        clk,
    input  logic        load,    // 1 loads word, 0 votes on one bit and moves
    input  logic [14:0] word,
    output logic [14:0] state    // the decoded word, fifteen clocks after the load
);

    logic [3:0] fails;           // the four checks that contain position 0
    logic       flip;

    assign fails[0] = state[0] ^ state[1] ^ state[3]  ^ state[7];
    assign fails[1] = state[0] ^ state[2] ^ state[6]  ^ state[14];
    assign fails[2] = state[0] ^ state[4] ^ state[12] ^ state[13];
    assign fails[3] = state[0] ^ state[8] ^ state[9]  ^ state[11];

    vote4 u_vote (.a(fails), .more(flip));

    always_ff @(posedge clk) begin
        if (load) state <= word;
        else      state <= {state[0] ^ flip, state[14:1]};
    end

endmodule
