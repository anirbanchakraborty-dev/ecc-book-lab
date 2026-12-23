% Reproduce every number in chapter 48 of Error Correction Coding,
% "Encoding and Syndrome Circuits", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch48_encoding_and_syndrome_circuits.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch48_encoding_and_syndrome_circuits.py and prints the same lines,
% which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A binary word of length n and a polynomial over GF(2) of degree
% below n are the same whole number, whose bit i is the coefficient of x^i, and
% every one is small enough for a double to hold exactly. A register is a whole
% number in the same way, with stage i holding bit i.
%
% The function tick advances a register by one clock, and it accepts a row of
% registers as well as one, so the lists of error patterns are clocked together.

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

% Circuits, one clock at a time

function s = tick (s, b, g, entry, feedback)
  % One clock of the dividing register for g. The input bit b joins stage 0
  % when entry is 'low' and the feedback wire when entry is 'high'.
  if (nargin < 5)
    feedback = true;
  end
  r = degree (g);
  top = floor (s / 2 ^ (r - 1));
  f = top;
  if (strcmp (entry, 'high'))
    f = bitxor (f, b);
  end
  if (! feedback)
    f = 0 * f;
  end
  s = 2 * (s - top * 2 ^ (r - 1));
  if (strcmp (entry, 'low'))
    s = s + b;
  end
  s = bitxor (s, f * (g - 2 ^ r));
end

function tr = load_word (y, n, g, entry)
  % The states after each of the n clocks that shift y in, leftmost bit first.
  s = 0;
  tr = zeros (1, n);
  for i = n - 1:-1:0
    s = tick (s, bitat (y, i), g, entry);
    tr(n - i) = s;
  end
end

function s = loaded (y, n, g, entry)
  s = load_word (y, n, g, entry)(end);
end

function [sent, tr] = encode (m, k, g)
  % The systematic encoder: k clocks with the feedback on, then r with it off.
  r = degree (g);
  s = 0;
  sent = 0;
  tr = [];
  for i = k - 1:-1:0
    b = bitat (m, i);
    sent = 2 * sent + b;
    s = tick (s, b, g, 'high');
    tr(end + 1) = s;
  end
  for i = 1:r
    sent = 2 * sent + floor (s / 2 ^ (r - 1));
    s = tick (s, 0, g, 'high', false);
    tr(end + 1) = s;
  end
end

function [sent, tr] = encode_h (m, k, n, h)
  % The k-stage encoder, whose new bit is the sum of the stages that h taps.
  s = m;
  tr = m;
  sent = 0;
  for i = 1:n
    sent = 2 * sent + floor (s / 2 ^ (k - 1));
    new = 0;
    for j = 0:k - 1
      new = bitxor (new, bitat (h, j) * bitat (s, k - 1 - j));
    end
    s = mod (2 * s, 2 ^ k) + new;
    tr(end + 1) = s;
  end
end

function fires = detector (n, g, t, entry)
  % The states the detector answers, one per pattern with an error at n - 1.
  P = patterns (n, t);
  P = P(any (P == n - 1, 2), :);
  fires = [];
  for e = words (P)
    fires(end + 1) = loaded (e, n, g, entry);
  end
  fires = unique (fires);
end

function [y, s] = meggitt_ungated (y, n, g, fires)
  % The low-end decoder without the gate that holds the detector at 0 while y is loaded.
  s = 0;
  for i = n - 1:-1:0
    s = tick (s, bitxor (bitat (y, i), double (any (fires == s))), g, 'low');
  end
  for i = 1:n
    hit = double (any (fires == s));
    y = rotate (bitxor (y, hit * 2 ^ (n - 1)), n, 1);
    s = tick (s, hit, g, 'low');
  end
end

function [y, s, tr, hits] = meggitt (y, n, g, fires, entry)
  s = loaded (y, n, g, entry);
  tr = zeros (1, n);
  hits = zeros (1, n);
  for i = 1:n
    hit = double (any (fires == s));
    tr(i) = s;
    hits(i) = hit;
    y = rotate (bitxor (y, hit * 2 ^ (n - 1)), n, 1);
    s = tick (s, hit, g, entry);
  end
end

function [y, i, clocks, seen] = trap_low (y, n, g, t)
  % Error trapping with the low-end register. A failure returns y = -1.
  r = degree (g);
  s = loaded (y, n, g, 'low');
  i = 0;
  seen = s;
  while (weight (s) > t)
    if (i == n - 1)
      y = -1;
      i = n;
      clocks = n;
      return;
    end
    s = tick (s, 0, g, 'low');
    y = rotate (y, n, 1);
    i = i + 1;
    seen(end + 1) = s;
  end
  y = rotate (y, n, n - r);
  clocks = i + n - r;
  for j = 1:r
    y = rotate (bitxor (y, floor (s / 2 ^ (r - 1)) * 2 ^ (n - 1)), n, 1);
    s = tick (s, 0, g, 'low', false);
    clocks = clocks + 1;
  end
  y = rotate (y, n, n - i);
  clocks = clocks + n - i;
end

function [y, i, clocks] = trap_high (y, n, g, t)
  % Error trapping with the high-end register.
  r = degree (g);
  s = loaded (y, n, g, 'high');
  i = 0;
  while (weight (s) > t)
    if (i == n - 1)
      y = -1;
      i = n;
      clocks = n;
      return;
    end
    s = tick (s, 0, g, 'high');
    y = rotate (y, n, 1);
    i = i + 1;
  end
  clocks = i;
  for j = 1:r
    y = rotate (bitxor (y, floor (s / 2 ^ (r - 1)) * 2 ^ (n - 1)), n, 1);
    s = tick (s, 0, g, 'high', false);
    clocks = clocks + 1;
  end
  while (mod (clocks, n) != 0)
    y = rotate (y, n, 1);
    clocks = clocks + 1;
  end
end

% Trapping by enumeration

function m = zero_run (p, n)
  p = sort (p(p >= 0));
  if (isempty (p))
    m = n;
  else
    m = max (mod ([p(2:end), p(1)] - p - 1, n));
  end
end

function hit = trapped (e, n, g, t)
  % One row per rotation, one column per word: is the syndrome's weight at most t?
  s = rem2 (e, g);
  hit = false (n, numel (e));
  for i = 1:n
    hit(i, :) = weight (s) <= t;
    s = tick (s, 0, g, 'low');
  end
end

function [total, caught, run_rule, equal, distinct] = trap_census (n, g, t)
  k = n - degree (g);
  P = patterns (n, t);
  e = words (P);
  total = numel (e);
  hit = trapped (e, n, g, t);
  got = any (hit, 1);
  caught = sum (got);
  runs = zeros (1, total);
  for i = 1:total
    runs(i) = zero_run (P(i, :), n);
  end
  run_rule = isequal (got, runs >= k);
  equal = true;
  for i = 1:n
    turned = rotate (e(hit(i, :)), n, i - 1);
    equal = equal && all (rem2 (turned, g) == turned);
  end
  distinct = numel (unique (rem2 (e, g))) == total;
end

function got = covered (e, n, g, t, guesses)
  s = rem2 (e, g);
  got = false (size (e));
  for i = 1:n
    got = got | weight (s) <= t;
    for j = guesses
      got = got | weight (bitxor (s, rem2 (2 ^ j, g))) <= t - 1;
    end
    s = tick (s, 0, g, 'low');
  end
end

b2 = @(s) bin2dec (s);
HAMMING = b2 ('1011');
G15_11 = b2 ('10011');
G15_7 = b2 ('111010001');
G15_5 = b2 ('10100110111');
GOLAY = b2 ('101011100011');
G31_21 = b2 ('11101101001');
CODES = [7, HAMMING, 1; 15, G15_11, 1; 15, G15_7, 2; 15, G15_5, 3; 23, GOLAY, 3; 31, G31_21, 2];

printf ('  %-62s %-16s stated\n', 'quantity', 'computed');

section ('An encoder that sends while it divides');
[sent, tr] = encode (b2 ('1101'), 4, HAMMING);
same ('states after each clock, message 1101', bits (tr, 3), '011 101 001 001 010 100 000');
same ('word sent', bits (sent, 7), '1101001');
same ('remainder of x^3 m(x)', bits (rem2 (b2 ('1101000'), HAMMING), 3), '001');
[sent, tr] = encode (b2 ('1010'), 4, HAMMING);
same ('states after each clock, message 1010', bits (tr, 3), '011 110 100 011 110 100 000');
same ('word sent', bits (sent, 7), '1010011');
ok = true;
emptied = true;
for m = 0:15
  [sent, tr] = encode (m, 4, HAMMING);
  ok = ok && rem2 (sent, HAMMING) == 0 && floor (sent / 8) == m;
  emptied = emptied && tr(end) == 0;
end
require ('all 16 messages: the word sent is a systematic codeword', ok);
[sent, tr] = encode (b2 ('10010110100'), 11, G15_11);
same ('(15,11), message 10010110100, state after 11 clocks', bits (tr(11), 4), '0100');
same ('word sent', bits (sent, 15), '100101101000100');
ones_in = zeros (1, 4);
for j = 0:10
  p = rem2 (2 ^ (4 + j), G15_11);
  for i = 0:3
    ones_in(i + 1) = ones_in(i + 1) + bitat (p, i);
  end
end
same ('(15,11) XOR gates of the encoder with one gate tree per parity bit', sum (ones_in - 1), 24);
same ('(15,11) XOR gates of the dividing encoder', sum (dec2bin (G15_11) == '1') - 1, 2);
require ('the register is empty after n clocks, all 16 messages of the (7,4) code', emptied);

section ('An encoder built from the check polynomial');
h = divmod2 (2 ^ 7 + 1, HAMMING);
same ('check polynomial of the (7,4) code', bits (h, 5), '10111');
[sent, tr] = encode_h (b2 ('1101'), 4, 7, h);
same ('states, message 1101', bits (tr, 4), '1101 1010 0100 1001 0011 0111 1110 1101');
same ('word sent', bits (sent, 7), '1101001');
ok = true;
for m = 0:15
  ok = ok && encode (m, 4, HAMMING) == encode_h (m, 4, 7, h);
end
require ('all 16 messages: both encoders send the same word', ok);
h5 = divmod2 (2 ^ 15 + 1, G15_5);
same ('check polynomial of the (15,5) code', bits (h5, 6), '101011');
ok = true;
for m = 0:31
  ok = ok && encode (m, 5, G15_5) == encode_h (m, 5, 15, h5);
end
require ('all 32 messages of the (15,5) code: both encoders agree', ok);
same ('(15,5) two-input XORs, division encoder', weight (G15_5) - 1, 6);
same ('(15,5) two-input XORs, check-polynomial encoder', weight (h5) - 2, 2);

section ('The syndrome register');
y = b2 ('1111001');
same ('low-end states, 1111001', bits (load_word (y, 7, HAMMING, 'low'), 3), '001 011 111 100 011 110 110');
same ('high-end states, 1111001', bits (load_word (y, 7, HAMMING, 'high'), 3), '011 101 010 111 101 001 001');
same ('y mod g', bits (rem2 (y, HAMMING), 3), '110');
same ('x^3 y mod g', bits (rem2 (8 * y, HAMMING), 3), '001');
names = {'(7,4)', '(15,7)'};
sizes = [7, HAMMING; 15, G15_7];
for c = 1:2
  n = sizes(c, 1);
  g = sizes(c, 2);
  r = degree (g);
  low = true;
  high = true;
  for i = 0:n - 1
    low = low && loaded (2 ^ i, n, g, 'low') == rem2 (2 ^ i, g);
    high = high && loaded (2 ^ i, n, g, 'high') == rem2 (2 ^ (i + r), g);
  end
  require ([names{c}, ' low end leaves y mod g, every single position'], low);
  require ([names{c}, ' high end leaves x^r y mod g, every single position'], high);
end
ok = true;
turns = true;
for v = 0:127
  a = loaded (v, 7, HAMMING, 'low');
  b = loaded (v, 7, HAMMING, 'high');
  ok = ok && a == rem2 (v, HAMMING) && b == rem2 (8 * v, HAMMING);
  w = rotate (v, 7, 1);
  turns = turns && tick (a, 0, HAMMING, 'low') == loaded (w, 7, HAMMING, 'low') ...
          && tick (b, 0, HAMMING, 'high') == loaded (w, 7, HAMMING, 'high');
end
require ('(7,4) both formulas, all 128 words', ok);
low = zeros (1, 7);
high = zeros (1, 7);
for i = 0:6
  low(i + 1) = loaded (2 ^ i, 7, HAMMING, 'low');
  high(i + 1) = loaded (2 ^ i, 7, HAMMING, 'high');
end
same ('low-end states for one error at x^0 .. x^6', bits (low, 3), '001 010 100 011 110 111 101');
same ('high-end states for one error at x^0 .. x^6', bits (high, 3), '011 110 111 101 001 010 100');

section ('One clock for one rotation');
s = rem2 (y, HAMMING);
seen = zeros (1, 7);
direct = zeros (1, 7);
for i = 1:7
  seen(i) = s;
  direct(i) = rem2 (rotate (y, 7, i - 1), HAMMING);
  s = tick (s, 0, HAMMING, 'low');
end
same ('syndromes of the rotations of 1111001', bits (seen, 3), '110 111 101 001 010 100 011');
require ('the clock agrees with dividing each rotated word', isequal (seen, direct));
require ('(7,4) all 128 words, both ends', turns);

section ('The Meggitt decoder');
ends = {'low', '101', '110 111 101 000 000 000 000'; 'high', '100', '001 010 100 000 000 000 000'};
for c = 1:2
  e = ends{c, 1};
  fires = detector (7, HAMMING, 1, e);
  same (['(7,4) state that fires, ', e, ' end'], bits (fires, 3), ends{c, 2});
  [out, last, tr, hits] = meggitt (y, 7, HAMMING, fires, e);
  same (['states before each correcting clock, ', e, ' end'], bits (tr, 3), ends{c, 3});
  same ('detector output', hits, '0 0 1 0 0 0 0');
  same ('word left in the buffer and final register', [bits(out, 7), ' ', bits(last, 3)], '1101001 000');
  ok = true;
  for m = 0:15
    c0 = encode (m, 4, HAMMING);
    for err = [0, 2 .^ (0:6)]
      [out, last] = meggitt (bitxor (c0, err), 7, HAMMING, fires, e);
      ok = ok && out == c0 && last == 0;
    end
  end
  require ([e, ' end: all 16 codewords with 0 or 1 error decode'], ok);
end
fires = detector (7, HAMMING, 1, 'low');
wrong = 0;
for err = sum (2 .^ nchoosek (0:6, 2), 2)'
  [out, last] = meggitt (err, 7, HAMMING, fires, 'low');
  wrong = wrong + (last == 0);
end
same ('(7,4) double errors that end in a wrong codeword', wrong, 21);
part = 0;
for b = [1 0 1]
  part = tick (part, b, HAMMING, 'low');
end
same ('(7,4) state after 3 loading clocks of 1011001', bits (part, 3), '101');
same ('(7,4) 1011001 decoded without the loading gate', ...
      bits (meggitt_ungated (b2 ('1011001'), 7, HAMMING, fires), 7), '1011011');
for q = 1:2
  k = [4 7](q);
  g = [HAMMING G15_7](q);
  n = [7 15](q);
  held = detector (n, g, q, 'low');
  bare = 0;
  kept = 0;
  for m = 0:2 ^ k - 1
    c = encode (m, k, g);
    bare = bare + (meggitt_ungated (c, n, g, held) != c);
    kept = kept + (meggitt (c, n, g, held, 'low') != c);
  end
  same (sprintf ('(%d,%d) codewords damaged without the loading gate', n, k), bare, [15 127](q));
  same (sprintf ('(%d,%d) codewords damaged with it', n, k), kept, 0);
end

n = 15;
g = G15_7;
k = 7;
require ('111010001 divides x^15 + 1', rem2 (2 ^ 15 + 1, g) == 0);
same ('111010001 factors as 10011 times 11111', bits (clmul (b2 ('10011'), b2 ('11111')), 9), '111010001');
c = encode (b2 ('1011001'), k, g);
same ('(15,7) codeword of the message 1011001', bits (c, n), '101100100011110');
err = 2 ^ 13 + 2 ^ 4;
y15 = bitxor (c, err);
same ('received with errors at x^13 and x^4', bits (y15, n), '111100100001110');
same ('its syndrome', bits (rem2 (y15, g), 8), '01100100');
fires = detector (n, g, 2, 'low');
same ('(15,7) states that fire', numel (fires), 15);
[out, last, tr, hits] = meggitt (y15, n, g, fires, 'low');
same ('clocks at which the detector fires, counted from 0', find (hits) - 1, '1 10');
same ('the two states', bits (tr(hits == 1), 8), '11001000 11101000');
require ('the buffer holds the codeword and the register is empty', out == c && last == 0);
final = zeros (1, 256);
silent = true;
for s = 0:255
  [out, final(s + 1), tr, hits] = meggitt (s, n, g, fires, 'low');
  silent = silent && (final(s + 1) == 0 || ! any (hits));
end
same ('(15,7) syndromes that end with an empty register', sum (final == 0), 121);
same ('(15,7) syndromes that end with a nonzero register', sum (final != 0), 135);
require ('the detector never fires in the second group', silent);
triples = rem2 (sum (2 .^ nchoosek (0:14, 3), 2)', g);
same ('(15,7) triple errors', numel (triples), 455);
same ('  corrected to a wrong codeword', sum (final(triples + 1) == 0), 180);
same ('  reported as failures', sum (final(triples + 1) != 0), 275);
want = [1, 1, 15, 106, 254, 31];
for i = 1:6
  n = CODES(i, 1);
  g = CODES(i, 2);
  t = CODES(i, 3);
  same (sprintf ('(%d,%d) t = %d, states that fire', n, n - degree (g), t), numel (detector (n, g, t, 'low')), want(i));
end

section ('Error trapping');
n = 15;
g = G15_7;
[out, i, clocks, seen] = trap_low (y15, n, g, 2);
same ('(15,7) states until the trap', bits (seen, 8), '01100100 11001000 01000001');
same ('rotations before the trap', i, 2);
same ('rotated error', bits (rotate (err, n, 2), n), '000000001000001');
require ('the decoder returns the codeword', out == c);
same ('clocks after loading, low end', clocks, 30);
[out, i, clocks] = trap_high (y15, n, g, 2);
same ('rotations before the trap, high end', i, 9);
same ('clocks after loading, high end', clocks, 30);
require ('the high end returns the codeword too', out == c);
both = 0;
took = [];
for e = words (patterns (n, 2))
  a = trap_low (bitxor (c, e), n, g, 2);
  [b, i, clocks] = trap_high (bitxor (c, e), n, g, 2);
  both = both + (a == c && b == c);
  took(end + 1) = clocks;
end
same ('(15,7) patterns of at most 2 errors that both versions correct', both, 121);
same ('  of them finished in 15 clocks by the high end', sum (took == 15), 93);
same ('  most clocks, high end', max (took), 30);
want = {'8 8', '16 16', '121 121', '576 571', '2048 1289', '497 311'};
for i = 1:6
  n = CODES(i, 1);
  g = CODES(i, 2);
  t = CODES(i, 3);
  k = n - degree (g);
  [total, caught, rule, equal, distinct] = trap_census (n, g, t);
  same (sprintf ('(%d,%d) t = %d, patterns and trapped ones', n, k, t), [total, caught], want{i});
  require ('  n > tk exactly when every pattern is trapped', (n > t * k) == (total == caught));
  require ('  trapped exactly when k positions in a row are clean', rule);
  require ('  the syndrome is then the rotated error', equal);
  require ('  no two patterns share a syndrome', distinct);
end
s = rem2 (2 ^ 10 + 2 ^ 5 + 1, G15_5);
ws = zeros (1, 15);
for i = 1:15
  ws(i) = weight (s);
  s = tick (s, 0, G15_5, 'low');
end
same ('(15,5) errors at 10, 5, 0: syndrome weights', ws, '4 4 7 7 4 4 4 7 7 4 4 4 7 7 4');
P = patterns (15, 3);
P = P(! any (trapped (words (P), 15, G15_5, 3), 1), :);
missed = cell (1, rows (P));
for i = 1:rows (P)
  missed{i} = sprintf ('%d-%d-%d', fliplr (P(i, :)));
end
same ('(15,5) patterns missed', strjoin (missed, ' '), '10-5-0 11-6-1 12-7-2 13-8-3 14-9-4');

section ('Guessing one error outside the trap');
g = GOLAY;
same ('x^16 mod g', bits (rem2 (2 ^ 16, g), 11), '00110011011');
same ('x^17 mod g', bits (rem2 (2 ^ 17, g), 11), '01100110110');
e = words (patterns (23, 3));
require ('guesses 16 and 17 catch all 2048 patterns', all (covered (e, 23, g, 3, [16, 17])));
single = 0;
for j = 11:22
  got = covered (e, 23, g, 3, j);
  single = single + all (got);
  if (j == 16)
    alone = sum (got);
  end
end
same ('single guesses that catch all of them', single, 0);
same ('caught with the guess 16 alone', alone, 2025);
s = rem2 (2 ^ 16 + 2 ^ 8 + 1, g);
first = 'none';
for i = 0:22
  if (weight (s) <= 3)
    first = 'plain';
    break;
  end
  if (weight (bitxor (s, rem2 (2 ^ 16, g))) <= 2 || weight (bitxor (s, rem2 (2 ^ 17, g))) <= 2)
    first = sprintf ('%d %s', i, bits (s, 11));
    break;
  end
  s = tick (s, 0, g, 'low');
end
same ('errors at 16, 8, 0: rotation and state at the catch', first, '0 00010011010');

section ('Worked examples and exercises');
[sent, tr] = encode (b2 ('0110'), 4, HAMMING);
same ('message 0110: states', bits (tr, 3), '000 011 101 001 010 100 000');
same ('message 0110: word', bits (sent, 7), '0110001');
g = b2 ('1101');
[sent, tr] = encode (b2 ('1001'), 4, g);
same ('g = 1101, message 1001: states', bits (tr, 3), '101 111 011 011 110 100 000');
same ('g = 1101, message 1001: word', bits (sent, 7), '1001011');
same ('g = 1101: state that fires, low end', bits (detector (7, g, 1, 'low'), 3), '110');
same ('g = 1101: state that fires, high end', bits (detector (7, g, 1, 'high'), 3), '100');
y = b2 ('1011001');
same ('received 1011001, g = 1011: low-end states', bits (load_word (y, 7, HAMMING, 'low'), 3), ...
      '001 010 101 000 000 000 001');
[out, last, tr] = meggitt (y, 7, HAMMING, detector (7, HAMMING, 1, 'low'), 'low');
same ('  correcting states', bits (tr, 3), '001 010 100 011 110 111 101');
same ('  corrected word', bits (out, 7), '1011000');
sent = b2 ('100101101000100');
y = bitxor (sent, 2 ^ 9);
same ('(15,11) received with an error at x^9', bits (y, 15), '100100101000100');
same ('  low-end syndrome', bits (loaded (y, 15, G15_11, 'low'), 4), '1010');
fires = detector (15, G15_11, 1, 'low');
same ('  state that fires', bits (fires, 4), '1001');
[out, last, tr, hits] = meggitt (y, 15, G15_11, fires, 'low');
same ('  clock at which it fires', find (hits) - 1, 5);
require ('  the codeword returns', out == sent);
c = encode (1, 7, G15_7);
same ('(15,7) codeword of 0000001', bits (c, 15), '000000111010001');
[out, i, clocks, seen] = trap_low (bitxor (c, 2 ^ 9 + 2), 15, G15_7, 2);
same ('  errors at 9 and 1: states until the trap', bits (seen, 8), ...
      '01110001 11100010 00010101 00101010 01010100 10101000 10000001');
same ('  rotations', i, 6);
require ('  the codeword returns', out == c);
[total, caught] = trap_census (17, b2 ('100111001'), 2);
same ('(17,9) with g = 100111001, t = 2: patterns and trapped ones', [total, caught], '154 137');

printf ('\nAll chapter 48 numbers reproduced.\n');
