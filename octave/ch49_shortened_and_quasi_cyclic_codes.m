% Reproduce every number in chapter 49 of Error Correction Coding,
% "Shortened and Quasi-Cyclic Codes", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch49_shortened_and_quasi_cyclic_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch49_shortened_and_quasi_cyclic_codes.py and prints the same lines,
% which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary word of length n and a polynomial over GF(2) of degree
% below n are the same whole number, whose bit i is the coefficient of x^i, and
% every one is small enough for a double to hold exactly. A register is a whole
% number in the same way, with stage i holding bit i.
%
% The circuits accept a row of words as well as one word, so all the words of a
% code, or all 4096 words of 12 bits, are clocked together. The two circuits
% that the chapter draws gate by gate are the functions drawn_decoder and
% drawn_encoder, which run from an empty register to the last clock.

1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  if (isnumeric (s))
    s = jn (s);
  end
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    word = 'holds';
  else
    word = 'FAILS';
  end
  printf ('  %-62s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function s = jn (v)
  s = strtrim (sprintf ('%d ', v));
end

function s = bits (a, width)
  % One or more words as bits, highest degree first, joined by spaces.
  parts = cell (1, numel (a));
  for i = 1:numel (a)
    parts{i} = dec2bin (a(i), width);
  end
  s = strjoin (parts, ' ');
end

% Binary polynomials and words

function d = degree (a)
  d = -1;
  while (a >= 1)
    a = floor (a / 2);
    d = d + 1;
  end
end

function r = clmul (a, b)
  r = 0;
  while (b > 0)
    if (mod (b, 2) == 1)
      r = bitxor (r, a);
    end
    a = 2 * a;
    b = floor (b / 2);
  end
end

function [q, a] = divmod2 (a, g)
  q = 0;
  dg = degree (g);
  da = degree (a);
  while (a > 0 && da >= dg)
    q = q + 2 ^ (da - dg);
    a = bitxor (a, g * 2 ^ (da - dg));
    da = degree (a);
  end
end

function r = rem2 (a, g)
  % The remainder of each word in the row a.
  r = zeros (size (a));
  for i = 1:numel (a)
    [q, r(i)] = divmod2 (a(i), g);
  end
end

function b = bitat (a, i)
  b = mod (floor (a / 2 ^ i), 2);
end

function c = rotate (c, n, j)
  for i = 1:j
    top = floor (c / 2 ^ (n - 1));
    c = 2 * (c - top * 2 ^ (n - 1)) + top;
  end
end

function w = weight (a)
  w = zeros (size (a));
  while (any (a > 0))
    w = w + mod (a, 2);
    a = floor (a / 2);
  end
end

function P = patterns (n, t)
  % One row per set of at most t positions, padded with -1, the empty set first.
  P = -ones (1, max (t, 1));
  for w = 1:t
    C = nchoosek (0:n - 1, w);
    P = [P; C, -ones(rows (C), t - w)];
  end
end

function e = words (P)
  e = sum ((P >= 0) .* 2 .^ max (P, 0), 2)';
end

% Registers and codes

function s = step (s, g)
  % One clock of the dividing register for g with nothing at the inputs.
  r = degree (g);
  top = floor (s / 2 ^ (r - 1));
  s = bitxor (2 * (s - top * 2 ^ (r - 1)), top * (g - 2 ^ r));
end

function s = xpow (e, g)
  s = 1;
  for i = 1:e
    s = step (s, g);
  end
end

function tr = enter (y, n, g, a)
  % The states after each clock, one row per clock and one column per word.
  s = zeros (size (y));
  tr = zeros (n, numel (y));
  for i = n - 1:-1:0
    s = bitxor (step (s, g), a * bitat (y, i));
    tr(n - i, :) = s;
  end
end

function [sent, tr] = encode (m, k, g)
  r = degree (g);
  tr = enter (m, k, g, g - 2 ^ r);
  sent = m * 2 ^ r + tr(end, :);
end

function c = codewords (k, g)
  c = 0;
  for i = 0:k - 1
    c = [c, bitxor(c, g * 2 ^ i)];
  end
end

function d = distances (k, g)
  % Entry i is the minimum distance of the code with i message bits.
  d = zeros (1, k);
  best = Inf;
  space = 0;
  for i = 1:k
    new = bitxor (space, g * 2 ^ (i - 1));
    best = min (best, min (weight (new)));
    d(i) = best;
    space = [space, new];
  end
end

function ok = is_cyclic (n, k, g)
  c = codewords (k, g);
  ok = all (ismember (rotate (c, n, 1), c));
end

function f = detector (n, g, t)
  P = patterns (n, t);
  P = P(any (P == n - 1, 2), :);
  f = unique (rem2 (words (P), g));
end

function [y, s, S, H] = decode (y, n, g, fires, a, fix_, idle)
  % Load n bits through a, wait, then correct for n clocks. fix_ is added after a hit.
  s = enter (y, n, g, a)(end, :);
  for i = 1:idle
    s = step (s, g);
  end
  S = H = zeros (n, numel (y));
  for i = n - 1:-1:0
    hit = double (ismember (s, fires));
    S(n - i, :) = s;
    H(n - i, :) = hit;
    y = bitxor (y, hit * 2 ^ i);
    s = bitxor (step (s, g), fix_ * hit);
  end
end

function [out, s, S, H] = drawn_decoder (y, with_gate)
  % The (12,8) decoder of the chapter, gate by gate, for 12 + 12 clocks.
  if (nargin < 2)
    with_gate = true;
  end
  N = numel (y);
  s0 = s1 = s2 = s3 = out = zeros (1, N);
  buffer = zeros (12, N);
  S = H = zeros (24, N);
  for clock = 0:23
    correct = (clock >= 12);
    if (correct)
      in = zeros (1, N);
    else
      in = bitat (y, 11 - clock);
    end
    hit = s3 & ! s2 & ! s1 & s0;
    if (with_gate)
      hit = hit & correct;
    end
    if (correct)
      out = 2 * out + xor (buffer(12, :), hit);
    end
    buffer = [in; buffer(1:11, :)];
    n0 = xor (s3, hit);
    n1 = xor (s0, s3);
    n2 = s1;
    n3 = xor (s2, in);
    s0 = n0; s1 = n1; s2 = n2; s3 = n3;
    S(clock + 1, :) = 8 * s3 + 4 * s2 + 2 * s1 + s0;
    H(clock + 1, :) = hit;
  end
  s = S(end, :);
end

function c = double_errors (n, full, g)
  % Double errors at length n: all of them, and those pointing outside it.
  s = zeros (1, full);
  for i = 0:full - 1
    s(i + 1) = xpow (i, g);
  end
  place(s) = 0:full - 1;
  P = nchoosek (1:n, 2);
  spots = place(bitxor (s(P(:, 1)), s(P(:, 2))));
  c = [numel(spots), sum(spots >= n)];
end

% Circulants and quasi-cyclic codes

function out = times2 (a, b, m)
  % The product of a and b modulo x^m + 1, for a row a of polynomials.
  out = zeros (size (a));
  for i = 0:m - 1
    out = bitxor (out, bitat (a, i) * rotate (b, m, i));
  end
end

function c = circulant (a, m)
  c = zeros (1, m);
  for i = 0:m - 1
    c(m - i) = rotate (a, m, i);
  end
end

function b = reversed (a, m)
  b = 0;
  for i = 0:m - 1
    b = b + bitat (a, i) * 2 ^ mod (-i, m);
  end
end

function t = transposed (c, m)
  t = zeros (1, m);
  for j = 0:m - 1
    t(m - j) = sum (bitat (c, j) .* 2 .^ (m - 1:-1:0));
  end
end

function r = rank2 (c)
  basis = [];
  for row = c
    for b = basis
      row = min (row, bitxor (row, b));
    end
    if (row > 0)
      basis(end + 1) = row;
    end
  end
  r = numel (basis);
end

function a = gcd2 (a, b)
  while (b > 0)
    r = rem2 (a, b);
    a = b;
    b = r;
  end
end

function best = two_section_distance (a, m)
  v = 0;
  for i = 0:m - 1
    v = [v, bitxor(v, rotate (a, m, i))];
  end
  w = weight (0:2 ^ m - 1) + weight (v);
  best = min (w(2:end));
end

function [best, first, count] = best_circulant (m)
  a = 1:2 ^ m - 1;
  least = a;
  for i = 1:m - 1
    least = min (least, rotate (a, m, i));
  end
  best = first = count = 0;
  for a = a(least == a)
    d = two_section_distance (a, m);
    if (d > best)
      best = d; first = a; count = 0;
    end
    count = count + (d == best);
  end
end

function c = interleave (u, v, m)
  c = zeros (size (u));
  for i = 0:m - 1
    c = c + bitat (u, i) * 2 ^ (2 * i + 1) + bitat (v, i) * 2 ^ (2 * i);
  end
end

function [sent, S] = drawn_encoder (message)
  % The (8,4) encoder of the chapter, gate by gate, for 4 + 4 clocks.
  s0 = s1 = s2 = s3 = sent = zeros (size (message));
  S = zeros (8, numel (message));
  for clock = 0:7
    parity = mod (s3 + s2 + s1, 2);
    if (clock < 4)
      in = bitat (message, 3 - clock);
      sent = 2 * sent + in;
    else
      in = s3;
      sent = 2 * sent + parity;
    end
    s3 = s2; s2 = s1; s1 = s0; s0 = in;
    S(clock + 1, :) = 8 * s3 + 4 * s2 + 2 * s1 + s0;
  end
end

function big = expand (shifts, m)
  big = [];
  for i = 1:rows (shifts)
    block = zeros (1, m);
    for j = 1:columns (shifts)
      block = block * 2 ^ m + circulant (2 ^ shifts(i, j), m);
    end
    big = [big, block];
  end
end

function ok = two_check (a, m)
  checks = transposed (circulant (a, m), m) * 2 ^ m + 2 .^ (m - 1:-1:0);
  u = 0:2 ^ m - 1;
  c = u * 2 ^ m + times2 (u, a, m);
  ok = rank2 (checks) == m;
  for h = checks
    ok = ok && all (mod (weight (bitand (c, h)), 2) == 0);
  end
end

G4 = bin2dec ('10011');
G3 = bin2dec ('1011');
G8 = bin2dec ('111010001');
G10 = bin2dec ('11101101001');
G15 = bin2dec ('1000111110101111');
G6 = bin2dec ('1000011');
G7 = bin2dec ('10000011');
b = @(s) bin2dec (s);
all12 = 0:4095;

printf ('Reproducing the numbers of chapter 49, Shortened and Quasi-Cyclic Codes\n');
printf ('  %-62s %-16s stated\n', 'quantity', 'computed');

section ('Leaving Out Message Bits');
[sent, tr] = encode (b ('10110010'), 8, G4);
same ('states while the byte 10110010 enters', bits (tr, 4), '0011 0110 1111 1110 1111 1101 1010 0111');
same ('the codeword', bits (sent, 12), '101100100111');
[long, tr15] = encode (b ('10110010'), 11, G4);
same ('first three states of the full encoder on 00010110010', bits (tr15(1:3), 4), '0000 0000 0000');
same ('the full codeword', bits (long, 15), '000101100100111');
require ('the other states agree', isequal (tr15(4:end), tr));
full = codewords (11, G4);
full = full(full < 2 ^ 12);
same ('codewords of the (15,11) code that start with 000', numel (full), 256);
require ('they are the multiples of g of degree below 12', isequal (sort (full), sort (codewords (8, G4))));
require ('and the encoder produces exactly these', isequal (sort (encode (0:255, 8, G4)), sort (full)));
same ('n - k for (15,11), (12,8), (71,64)', [15 - 11, 12 - 8, 71 - 64], '4 4 7');

section ('What Shortening Keeps and What It Loses');
same ('distance for 1 to 11 message bits, g = 10011', distances (11, G4), '3 3 3 3 3 3 3 3 3 3 3');
same ('weight of 10011', weight (G4), 3);
same ('distance for 1 to 7 message bits, g = 111010001', distances (7, G8), '5 5 5 5 5 5 5');
same ('weight of 111010001', weight (G8), 5);
require ('11101101001 divides x^31 + 1', xpow (31, G10) == 1);
d10 = distances (21, G10);
same ('distance for 1 to 6 message bits, g = 11101101001', d10(1:6), '7 7 7 5 5 5');
require ('and it is 5 for 4 to 21 message bits', all (d10(4:end) == 5));
same ('weight of 11101101001', weight (G10), 7);
require ('1000111110101111 divides x^31 + 1', xpow (31, G15) == 1);
d15 = distances (16, G15);
same ('distance for 1 to 6 message bits, g = 1000111110101111', d15(1:6), '11 8 8 8 7 7');
require ('and it is 7 for 5 to 16 message bits', all (d15(5:end) == 7));
same ('weight of 1000111110101111', weight (G15), 11);
same ('the (6,3) code', bits (sort (codewords (3, G3)), 6), '000000 001011 010110 011101 100111 101100 110001 111010');
same ('101100 rotated once', bits (rotate (b ('101100'), 6, 1), 6), '011001');
same ('remainder of 011001 by 1011', bits (rem2 (b ('011001'), G3), 3), '100');
same ('remainder of x^6 + 1 by x^3 + x + 1', bits (bitxor (xpow (6, G3), 1), 3), '100');
for c = [G3, G4, b('11111'), G8, b('101'); 7, 15, 15, 15, 14]
  g = c(1);
  n = c(2);
  r = degree (g);
  cyc = [];
  div = [];
  for len = r + 1:n
    if (is_cyclic (len, len - r, g))
      cyc(end + 1) = len;
    end
    if (xpow (len, g) == 1)
      div(end + 1) = len;
    end
  end
  require (["cyclic exactly when g divides x^n' + 1, g = ", bits(g, r + 1)], isequal (cyc, div));
  if (g == b ('11111'))
    same ('lengths up to 15 where 11111 gives a cyclic code', cyc, '5 10 15');
  end
  if (g == G3 || g == G4)
    same (sprintf ('lengths up to %d where %s gives one', n, bits (g, r + 1)), cyc, n);
  end
end

section ('Lining Up the Syndrome Register');
y = bitxor (sent, 2 ^ 11);
same ('the received word', bits (y, 12), '001100100111');
fires = detector (15, G4, 1);
same ('the state for which the full decoder waits', bits (fires, 4), '1001');
low = enter (y, 12, G4, 1);
same ('states with low-end entry', bits (low, 4), '0000 0000 0001 0011 0110 1100 1010 0111 1110 1110 1110 1110');
same ('the last of them', bits (low(end), 4), '1110');
same ('three more clocks', bits ([xpow(12, G4), xpow(13, G4), xpow(14, G4)], 4), '1111 1101 1001');
[wrong, fin, S, H] = decode (y, 12, G4, fires, 1, 1, 0);
same ('the unchanged decoder returns', bits (wrong, 12), '001000100111');
same ('its register ends at', bits (fin, 4), '0000');
same ('the correcting clock in which it fires', find (H, 1), 4);
[late, fin] = decode (2 .^ (0:11), 12, G4, fires, 1, 1, 0);
require ('errors at 3 to 11: position p - 3 is flipped and the end is 0', ...
         isequal (late(4:12), 2 .^ (3:11) + 2 .^ (0:8)) && all (fin(4:12) == 0));
require ('errors at 0 to 2: nothing is flipped and the end is not 0', ...
         isequal (late(1:3), [1, 2, 4]) && all (fin(1:3) > 0));
same ('x^3 modulo g', bits (xpow (3, G4), 4), '1000');
good = enter (y, 12, G4, 8);
same ('states with entry at stage 3', bits (good, 4), '0000 0000 1000 1011 0101 1010 1111 1101 1001 1001 1001 1001');
same ('the last of them', bits (good(end), 4), '1001');
for a = [1, 3, 8, 5]
  want = zeros (1, 4096);
  for w = all12
    [q, want(w + 1)] = divmod2 (clmul (a, w), G4);
  end
  require (['entry word ', bits(a, 4), ' leaves a(x) y(x) mod g for all 4096 words'], ...
           isequal (enter (all12, 12, G4, a)(end, :), want));
end
stated = {'(12,8)', '1000 1001', '1110 1111', '1011';
          '(38,32)', '100010 100001', '101100 011011', '100101';
          '(71,64)', '0000111 1000001', '0011011 0110110', '0001001'};
cases = [15, G4, 3; 63, G6, 25; 127, G7, 56];
for i = 1:3
  n = cases(i, 1);
  g = cases(i, 2);
  short = cases(i, 3);
  r = degree (g);
  same ([stated{i, 1}, ': entry, detector'], bits ([xpow(short, g), xpow(n - 1, g)], r), stated{i, 2});
  same ([stated{i, 1}, ': low-end detector, correction word'], ...
        bits ([xpow(n - short - 1, g), xpow(n - short, g)], r), stated{i, 3});
  same ([stated{i, 1}, ': entry word of the high-end form'], bits (xpow (short + r, g), r), stated{i, 4});
end

section ('A Meggitt Decoder for the Shortened Word');
[out, fin, S, H] = drawn_decoder (y);
same ('the drawn decoder returns', bits (out, 12), '101100100111');
same ('its register ends at', bits (fin, 4), '0000');
same ('clocks in which the correction is 1', find (H)', '13');
same ('clocks to load and to correct', 12 + 12, 24);
[done, ends] = drawn_decoder (all12);
[o2, e2] = decode (all12, 12, G4, fires, 8, 1, 0);
require ('the drawn decoder and the general one agree on all 4096 words', isequal (done, o2) && isequal (ends, e2));
[o3, e3] = decode (all12, 12, G4, fires, 1, 1, 3);
require ('three idle clocks give the same result on all 4096 words', isequal (o2, o3) && isequal (e2, e3));
[o4, e4] = decode (all12, 12, G4, xpow (11, G4), 1, 15, 0);
require ('so does the detector 1110 with the correction word 1111', isequal (o2, o4) && isequal (e2 == 0, e4 == 0));
code = codewords (8, G4);
near = -ones (1, 4096);
near(code + 1) = code;
for p = 0:11
  near(bitxor (code, 2 ^ p) + 1) = code;
end
in = near >= 0;
same ('words within distance 1 of a codeword', sum (in), 3328);
require ('each of them is decoded and ends at 0', isequal (done(in), near(in)) && all (ends(in) == 0));
require ('each other word ends at a nonzero state', all (ends(! in) > 0));
same ('words that end at a nonzero state', sum (! in), 768);
same ('of these, words that were altered on the way', sum (done(! in) != all12(! in)), 0);
code = encode (0:255, 8, G4);
[o5, e5] = drawn_decoder (code, false);
same ('error-free codewords that survive when correct is ignored', sum (o5 == code & e5 == 0), 208);
[o6, e6, S, H] = drawn_decoder (b ('000011100001'), false);
require ('000011100001 is a codeword', rem2 (b ('000011100001'), G4) == 0);
same ('with correct ignored it becomes, with the final state', [bits(o6, 12), ' ', bits(e6, 4)], '000011100000 0000');
same ('clocks in which the detector fires', find (H)', '9 24');
fires2 = detector (15, G8, 2);
same ('states on the list of the (15,7) decoder', numel (fires2), 15);
a2 = xpow (3, G8);
same ('x^3 modulo 111010001', bits (a2, 8), '00001000');
same ('distance of the (12,4) code', distances (4, G8)(end), 5);
code2 = codewords (4, G8);
near2 = -ones (1, 4096);
for e = words (patterns (12, 2))(:)'
  near2(bitxor (code2, e) + 1) = code2;
end
[done2, ends2] = decode (all12, 12, G8, fires2, a2, 1, 0);
in = near2 >= 0;
same ('words within distance 2 of a codeword of the (12,4) code', sum (in), 1264);
require ('each is decoded and ends at 0', isequal (done2(in), near2(in)) && all (ends2(in) == 0));
require ('each other word ends at a nonzero state', all (ends2(! in) > 0));
same ('words farther away', sum (! in), 2832);
same ('of these, words altered before the failure shows', sum (done2(! in) != all12(! in)), 576);
[out, fin] = decode (7, 12, G8, fires2, a2, 1, 0);
same ('three errors 000000000111: output and final state', [bits(out, 12), ' ', bits(fin, 8)], '001000000111 01110100');
same ('double errors in 12 places, and those pointing outside', double_errors (12, 15, G4), '66 15');
same ('double errors that end in a wrong codeword', 66 - 15, 51);
P = nchoosek (0:11, 2);
require ('the drawn decoder agrees', sum (ends(sum (2 .^ P, 2) + 1) > 0) == 15);
counts = zeros (11, 2);
for n = 5:15
  counts(n - 4, :) = double_errors (n, 15, G4);
end
same ('double errors for lengths 5 to 15', counts(:, 1)', '10 15 21 28 36 45 55 66 78 91 105');
same ('of these, reported as failures', counts(:, 2)', '7 9 12 16 18 18 16 15 12 7 0');
same ('double errors in the (71,64) code, and those reported', double_errors (71, 127, G7), '2485 1090');

section ('Rotating by Several Places');
u = 0:7;
v = times2 (u, 3, 3);
same ('parity of 100, 010 and 001', bits (times2 ([4, 2, 1], 3, 3), 3), '101 110 011');
same ('the eight codewords', bits (8 * u + v, 6), '000000 001011 010110 011101 100101 101110 110011 111000');
same ('minimum distance', two_section_distance (3, 3), 3);
require ('rotating both sections gives a codeword again', ...
         all (ismember (8 * rotate (u, 3, 1) + rotate (v, 3, 1), 8 * u + v)));
mixed = interleave (u, v, 3);
same ('100 101 interleaved', bits (interleave (4, 5, 3), 6), '110001');
same ('rotated by two places', bits (rotate (b ('110001'), 6, 2), 6), '000111');
same ('001 011 interleaved', bits (interleave (1, 3, 3), 6), '000111');
same ('rotated by one place', bits (rotate (b ('110001'), 6, 1), 6), '100011');
require ('the interleaved code is closed under two places', all (ismember (rotate (mixed, 6, 2), mixed)));
require ('and 100011 is not in it', ! ismember (b ('100011'), mixed));

section ('Circulant Matrices Are Polynomials');
same ('rows of C(x + 1) for m = 3', bits (circulant (3, 3), 3), '101 110 011');
same ('rows of C(x^2 + x + 1) for m = 4', bits (circulant (7, 4), 4), '1011 1101 1110 0111');
ok = true;
checked = true;
for m = 1:6
  for a = 0:2 ^ m - 1
    ca = circulant (a, m);
    ok = ok && isequal (transposed (ca, m), circulant (reversed (a, m), m));
    ok = ok && rank2 (ca) == m - degree (gcd2 (2 ^ m + 1, a));
    checked = checked && two_check (a, m);
    for c = 0:2 ^ m - 1
      ab = times2 (ca, c, m);
      ok = ok && isequal (ab, circulant (times2 (a, c, m), m)) && isequal (ab, times2 (circulant (c, m), a, m));
    end
  end
end
require ('product, transpose and rank for all circulants with m up to 6', ok);
same ('gcd of x^3 + 1 and x + 1, and the rank of C(x + 1)', [bits(gcd2 (9, 3), 2), ' ', jn(rank2 (circulant (3, 3)))], '11 2');
same ('(x^2 + x + 1)^2 modulo x^4 + 1', bits (times2 (7, 7, 4), 4), '0100');
same ('the inverse of x^2 + x + 1 modulo x^4 + 1', bits (find (times2 (0:15, 7, 4) == 1) - 1, 4), '1101');
same ('a(1/x) for x^2 + x + 1 and m = 4', bits (reversed (7, 4), 4), '1101');
require ('[C(a)^T I] checks every codeword of [I C(a)], m up to 6', checked);
r = rank2 (9 * circulant (3, 3));
same ('rank of [C(x+1) C(x+1)] and the dimension, m = 3', [r, 6 - r], '2 4');

section ('How Far Apart the Codewords Are');
best = zeros (1, 12);
first = best;
count = best;
for m = 2:12
  [best(m), first(m), count(m)] = best_circulant (m);
end
same ('best distance for m = 2 to 12', best(2:12), '2 3 4 4 4 4 5 6 6 7 8');
claims = {3, '011 1'; 4, '0111 1'; 8, '00010111 4'; 11, '00010110111 2'; 12, '000101111011 2'};
for i = 1:rows (claims)
  m = claims{i, 1};
  same (sprintf ('m = %d: first a, and the number of classes that reach it', m), ...
        [bits(first(m), m), ' ', jn(count(m))], claims{i, 2});
end
same ('rank of C(a) for that a with m = 12', rank2 (circulant (first(12), 12)), 12);

section ('Encoding with Circulants');
[sent, S] = drawn_encoder (b ('1011'));
same ('codeword of 1011', bits (sent, 8), '10110010');
same ('states over the eight clocks', bits (S, 4), '0001 0010 0101 1011 0111 1110 1101 1011');
[sent, S] = drawn_encoder (0:15);
require ('the drawn encoder gives (u, u a) for all 16 messages', isequal (sent, 16 * (0:15) + times2 (0:15, 7, 4)));
require ('and the register ends with the message', isequal (S(end, :), 0:15));
[u, v] = meshgrid (0:15, 0:15);
u = u(:)';
v = v(:)';
require ('rotating the sections rotates the syndrome, all 256 words', ...
         isequal (bitxor (times2 (rotate (u, 4, 1), 7, 4), rotate (v, 4, 1)), ...
                  rotate (bitxor (times2 (u, 7, 4), v), 4, 1)));

section ('A Large Matrix from a Small Table');
big = expand ([0, 0, 0; 0, 1, 2], 5);
same ('rows, columns and ones', [numel(big), 15, sum(weight (big))], '10 15 30');
same ('ones in each row', unique (weight (big)), '3');
colsum = zeros (1, 15);
for j = 0:14
  colsum(j + 1) = sum (bitat (big, j));
end
same ('ones in each column', unique (colsum), '2');
same ('rank, and the dimension of the code', [rank2(big), 15 - rank2(big)], '9 6');
same ('rows and columns for 46 by 68 blocks of size 384', [46 * 384, 68 * 384], '17664 26112');

section ('Worked Examples');
[sent, tr] = encode (b ('01010111'), 8, G4);
same ('states while the byte 01010111 enters', bits (tr, 4), '0000 0011 0110 1111 1101 1010 0100 1011');
same ('the codeword', bits (sent, 12), '010101111011');
y = bitxor (sent, 2 ^ 5);
[out, fin, S, H] = drawn_decoder (y);
same ('received with an error at x^5', bits (y, 12), '010101011011');
same ('states while it loads', bits (S(1:12), 4), '0000 1000 0011 1110 1111 0101 1010 1111 0101 1010 1111 0101');
same ('states while it is corrected', bits (S(13:24), 4), '1010 0111 1110 1111 1101 1001 0000 0000 0000 0000 0000 0000');
same ('the clock of the correction, the output and the final state', ...
      [jn(find (H, 1)), ' ', bits(out, 12), ' ', bits(fin, 4)], '19 010101111011 0000');
same ('x^6, x^12, x^24, x^25 modulo x^6 + x + 1', ...
      bits ([xpow(6, G6), xpow(12, G6), xpow(24, G6), xpow(25, G6)], 6), '000011 000101 010001 100010');
same ('x^62 modulo x^6 + x + 1', bits (xpow (62, G6), 6), '100001');
sent = b ('101100100111');
[out, fin, S] = drawn_decoder (bitxor (sent, 2 ^ 11 + 1));
same ('errors at x^11 and x^0: register before correction', bits (S(12), 4), '0001');
same ('output and final state', [bits(out, 12), ' ', bits(fin, 4)], '001100100110 1111');
require ('x^11 + x^0 leaves the remainder of x^12', bitxor (xpow (11, G4), 1) == xpow (12, G4));
[out, fin, S] = drawn_decoder (bitxor (sent, 2 ^ 11 + 2 ^ 9));
same ('errors at x^11 and x^9: register before correction', bits (S(12), 4), '0110');
same ('output and final state', [bits(out, 12), ' ', bits(fin, 4)], '000100100011 0000');
require ('x^11 + x^9 leaves the remainder of x^2', bitxor (xpow (11, G4), xpow (9, G4)) == xpow (2, G4));
s = bitxor (times2 (b ('1001'), 7, 4), b ('0010'));
same ('syndrome of 1001 0010 in the (8,4) code, and its rotations', bits ([s, rotate(s, 4, 1), rotate(s, 4, 2)], 4), '1110 1101 1011');
same ('syndrome of an error at x^3 of the first section', bits (times2 (8, 7, 4), 4), '1011');

section ('Exercises');
same ('(8,4) shortened from (15,11): distance, x^7 modulo g', [jn(distances (4, G4)(end)), ' ', bits(xpow (7, G4), 4)], '3 1011');
same ('x^14 + 1 modulo x^4 + x + 1', bits (bitxor (xpow (14, G4), 1), 4), '1000');
same ('distance of the cyclic (10,6) code of 11111', distances (6, b ('11111'))(end), 2);
[out, fin, S, H] = decode (b ('001100100111'), 12, G4, b ('1110'), 1, b ('1111'), 0);
same ('with the detector 1110: output, final state, clock', ...
      [bits(out, 12), ' ', bits(fin, 4), ' ', jn(find (H, 1))], '101100100111 0000 1');
same ('1110 shifted once', bits (step (b ('1110'), G4), 4), '1111');
[sent, S] = drawn_encoder (b ('1101'));
same ('codeword of 1101 and the states', [bits(sent, 8), ' ', bits(S, 4)], '11010001 0001 0011 0110 1101 1011 0111 1110 1101');
same ('gcd of x^6 + 1 and x^2 + x + 1, and the rank of the circulant', ...
      [bits(gcd2 (65, 7), 3), ' ', jn(rank2 (circulant (7, 6)))], '111 4');
same ('dimension of the code with two such blocks', 12 - rank2 (65 * circulant (7, 6)), 8);
d = [];
for a = {'00111', '01011', '01111', '11111'}
  d(end + 1) = two_section_distance (b (a{1}), 5);
end
same ('distance for m = 5 and a = 00111, 01011, 01111, 11111', d, '4 4 4 2');

printf ('\nAll chapter 49 numbers reproduced.\n');
