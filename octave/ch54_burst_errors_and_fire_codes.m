% Reproduce every number in chapter 54 of Error Correction Coding,
% "Burst Errors and Fire Codes", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch54_burst_errors_and_fire_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch54_burst_errors_and_fire_codes.py
% and prints the same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A polynomial over GF(2) is a whole number whose bit i is the
% coefficient of x^i, held in a double, which is exact below 2^53. A pattern on
% up to 35 positions fits in one, and the syndrome of a burst further up the word
% comes from clocking the register, so no number here passes 2^53. Most of the
% functions take a row of such numbers and work on all of them at once.
1;

addpath (fullfile (fileparts (mfilename ('fullpath')), 'common'));

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = jn (c);
  end
  if (isnumeric (s))
    s = jn (s);
  end
  printf ('  %-66s %-16s %s\n', label, c, s);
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
  printf ('  %-66s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ("\n%s\n", name);
end

function s = jn (v)
  s = strtrim (sprintf ('%d ', v));
end

function d = degree (v)
  d = floor (log2 (v));
end

function o = times (a, b)
  o = 0;
  for i = 0:degree (b)
    if (bitget (b, i + 1))
      o = bitxor (o, a * 2 ^ i);
    end
  end
end

% Every entry of a modulo g, for entries below 2^top.
function a = md (a, g, top)
  if (nargin < 3)
    top = degree (max ([a(:); 1])) + 1;
  end
  r = degree (g);
  for i = top - 1:-1:r
    hot = logical (bitget (a, i + 1));
    a(hot) = bitxor (a(hot), g * 2 ^ (i - r));
  end
end

% One clock of the register modulo g, for every entry of v.
function v = tick (v, g)
  v = 2 * v;
  hot = v >= 2 ^ degree (g);
  v(hot) = bitxor (v(hot), g);
end

function e = period (g)
  v = md (2, g);
  e = 1;
  while (v != 1)
    v = tick (v, g);
    e = e + 1;
  end
end

function v = rotate (v, i, n)
  i = mod (i, n);
  high = floor (v / 2 ^ (n - i));
  v = (v - high * 2 ^ (n - i)) * 2 ^ i + high;
end

% Every burst pattern of exactly this length, constant term 1.
function b = shapes (len)
  if (len == 1)
    b = 1;
  else
    b = (2 ^ (len - 1) + 1):2:(2 ^ len - 1);
  end
end

% The syndromes of the bursts up to a length, one row for each place: x^i B(x) mod g.
function s = burst_syndromes (n, g, longest)
  row = md (1:2:(2 ^ longest - 1), g, longest);
  s = zeros (n, numel (row));
  for i = 1:n
    s(i, :) = row;
    row = tick (row, g);
  end
end

function ok = corrects (n, g, longest)
  s = burst_syndromes (n, g, longest)(:);
  ok = all (s != 0) && numel (unique (s)) == numel (s);
end

function [i, s] = trap (s, n, g, b)
  for i = 0:n - 1
    if (s < 2 ^ b)
      return;
    end
    s = tick (s, g);
  end
  i = -1;
end

function t = outcomes (n, g, b, len)
  t = [0, 0, 0, 0];
  for shape = shapes (len)
    for i = 0:n - 1
      e = rotate (shape, i, n);
      s = md (e, g);
      if (s == 0)
        t(4) = t(4) + 1;
        continue;
      end
      [clocks, held] = trap (s, n, g, b);
      if (clocks < 0)
        t(3) = t(3) + 1;
      elseif (rotate (held, n - clocks, n) == e)
        t(1) = t(1) + 1;
      else
        t(2) = t(2) + 1;
      end
    end
  end
end

% The Fire decoder with one register modulo x^c + 1 and one modulo p.
function [t, u, ring, place] = two_registers (e, c, p, b)
  ring = md (e, 2 ^ c + 1);
  small = md (e, p);
  ep = period (p);
  t = 0;
  while (! (mod (ring, 2) == 1 && ring < 2 ^ b))
    ring = tick (ring, 2 ^ c + 1);
    t = t + 1;
  end
  u = 0;
  while (small != ring)
    small = tick (small, p);
    u = u + 1;
  end
  j = 0:lcm (c, ep) - 1;
  place = j(mod (j + t, c) == 0 & mod (j + u, ep) == 0)(1);
end

G7 = bin2dec ('11101');
G15 = bin2dec ('1111001');
G35 = bin2dec ('101101011');

section ('A burst, and one that runs around the end');
word = bin2dec ('1010011');
e = bin2dec ('0011000');
same ('the codeword of (7,3) for the message 101', dec2bin (5 * 16 + md (5 * 16, G7), 7), '1010011');
same ('sent 1010011 with positions 4 and 3 wrong', dec2bin (bitxor (word, e), 7), '1001011');
same ('weights of the seven nonzero codewords of (7,3)', ...
      arrayfun (@(m) sum (bitget (times (m, G7), 1:7)), 1:7), '4 4 4 4 4 4 4');
same ('burst patterns of length 1 to 5', arrayfun (@(b) numel (shapes (b)), 1:5), '1 1 2 4 8');
all_places = [];
for i = 0:14
  all_places = [all_places, arrayfun(@(b) rotate (b, i, 15), 1:2:7)];
end
same ('bursts of length 3 or less around 15 positions', numel (unique (all_places)), 60);
same ('patterns of 3 or fewer wrong bits in 15, the empty one included', ...
      sum (arrayfun (@(t) nchoosek (15, t), 0:3)), 576);
same ('check bits that count needs: bursts to 3, any 3 bits', [degree(60) + 1, degree(575) + 1], '6 10');
same ('x^14 + 1 as a rotation of 11', dec2bin (rotate (3, 14, 15), 15), '100000000000001');
same ('the exercise, 1101 started at place 14', dec2bin (rotate (13, 14, 15), 15), '100000000000110');

section ('The Reiger bound and the count');
same ('2b for b = 2, 3, 4, 5, 12', 2 * [2, 3, 4, 5, 12], '4 6 8 10 24');
b = 2:4;
same ('longest cyclic length the count allows at r = 2b, b = 2, 3, 4', floor ((4 .^ b - 1) ./ 2 .^ (b - 1)), '7 15 31');
lengths = [7, 15, 15];
found = {'10111 11101', '1001111 1111001', '100010111 111010001'};
for b = 2:4
  best = 0;
  names = '';
  for g = (4 ^ b + 1):2:(2 * 4 ^ b - 1)
    n = period (g);
    if (n > 2 * b && n * 2 ^ (b - 1) + 1 <= 4 ^ b && n >= best && corrects (n, g, b))
      if (n > best)
        names = '';
      end
      best = n;
      names = strtrim ([names, ' ', dec2bin(g)]);
    end
  end
  same (sprintf ('longest cyclic code with b = %d and r = %d', b, 2 * b), best, lengths(b - 1));
  same ('  its generators', names, found{b - 1});
end
same ('(x + 1)(x^3 + x + 1)', dec2bin (times (3, 11)), '11101');
same ('(x^4 + x + 1)(x^2 + x + 1)', dec2bin (times (19, 7)), '1111001');
same ('(x^4 + x + 1)(x^4 + x^3 + x^2 + x + 1)', dec2bin (times (19, 31)), '111010001');
same ('syndromes used by (7,3) and by (15,9), 0 included', [7 * 2 + 1, 15 * 4 + 1], '15 61');
g = bin2dec ('111010001');
pairs = 0;
for x = [1, 2 .^ (1:14) + 1]
  for i = 0:14
    pairs(end + 1) = md (rotate (x, i, 15), g);
  end
end
same ('different syndromes of 2 or fewer wrong bits under 111010001', numel (unique (pairs)), 1 + 15 + 105);

same ('check bits the count needs at n = 15, 16, 35 for b = 3', degree (4 * [15, 16, 35]) + 1, '6 7 8');
same ('  and for n, b = 21, 2, then 105, 4, then 279, 5, then 224, 12', ...
      degree ([21, 105, 279, 224] .* 2 .^ ([2, 4, 5, 12] - 1)) + 1, '6 10 13 19');

section ('Error trapping on the (7,3) code, clock by clock');
cases = {'positions 4 and 3 wrong', '0011000', '0101 1010 1001 1111 0011', 4, '0011';
         'positions 6 and 0 wrong', '1000001', '1111 0011', 1, '0011';
         'positions 5, 4 and 3 wrong', '0111000', '0010', 0, '0010';
         'positions 6 and 5 wrong', '1100000', '1001 1111 0011', 2, '0011'};
for k = 1:rows (cases)
  s = md (bin2dec (cases{k, 2}), G7);
  [clocks, held] = trap (s, 7, G7, 2);
  seen = '';
  for i = 0:clocks
    seen = [seen, ' ', dec2bin(s, 4)];
    s = tick (s, G7);
  end
  same ([cases{k, 1}, ', the register'], strtrim (seen), cases{k, 3});
  same ('  clocks to the trap', clocks, cases{k, 4});
  same ('  pattern trapped', dec2bin (held, 4), cases{k, 5});
end
same ("the exercise's received word", dec2bin (bitxor (bin2dec ('0011101'), bin2dec ('1100000')), 7), '1111101');
same ('sent 1010011 with positions 5, 4 and 3 wrong', dec2bin (bitxor (word, bin2dec ('0111000')), 7), '1101011');
wrong = bitxor (bitxor (word, bin2dec ('0111000')), 2);
same ('what the decoder hands on', dec2bin (wrong, 7), '1101001');
same ('  its syndrome and its distance from the word sent', ...
      [md(wrong, G7), sum(bitget (bitxor (wrong, word), 1:7))], '0 4');
s = md (5 * 2 ^ 6, G15);
same ('101 at positions 8 to 6 of (15,9): syndrome', dec2bin (s, 6), '101111');
[clocks, held] = trap (s, 15, G15, 3);
same ('  clocks to the trap and pattern', [jn(clocks), ' ', dec2bin(held, 6)], '9 000101');
sizes = [7, G7, 2, 14; 15, G15, 3, 60; 35, G35, 3, 140];
for k = 1:3
  n = sizes(k, 1);
  g = sizes(k, 2);
  b = sizes(k, 3);
  good = 0;
  for len = 1:b
    good = good + outcomes (n, g, b, len)(1);
  end
  same (sprintf ('bursts up to %d put right by trapping in the (%d,%d) code', b, n, n - degree (g)), good, sizes(k, 4));
end

section ('The Fire code with b = 3');
c = bin2dec ('100001');
p = bin2dec ('1011');
same ('(x^5 + 1)(x^3 + x + 1)', dec2bin (times (c, p)), '101101011');
same ('period of x^3 + x + 1, of x^5 + 1 and of g', [period(p), period(c), period(G35)], '7 5 35');
same ('length, message bits and check bits', [35, 35 - degree(G35), degree(G35)], '35 27 8');
require ('0 and all 140 bursts up to length 3 have different syndromes', corrects (35, G35, 3));
same ('syndromes used, of 256', 35 * 4 + 1, 141);
e = 5 * 2 ^ 17;
ring = md (e, c);
small = md (e, p);
same ('101 at place 17: remainders modulo x^5 + 1 and p', [dec2bin(ring, 5), ' ', dec2bin(small, 3)], '10100 100');
seen = {'', ''};
for i = 1:5
  if (i < 5)
    seen{1} = [seen{1}, ' ', dec2bin(ring, 5)];
  end
  seen{2} = [seen{2}, ' ', dec2bin(small, 3)];
  ring = tick (ring, c);
  small = tick (small, p);
end
same ('  the ring, clock by clock', strtrim (seen{1}), '10100 01001 10010 00101');
same ('  the small register, clock by clock', strtrim (seen{2}), '100 011 110 111 101');
[t, u, held, place] = two_registers (e, 5, p, 3);
same ('  clocks of each, pattern and place', sprintf ('%d %d %s %d', t, u, dec2bin (held, 3), place), '3 4 101 17');
same ('  clocks to trap the same burst with one register', trap (md (e, G35), 35, G35, 3), 18);
good = 0;
for shape = 1:2:7
  for j = 0:34
    [t, u, held, place] = two_registers (rotate (shape, j, 35), 5, p, 3);
    good = good + (held == shape && place == j);
  end
end
same ('bursts the two registers put right', good, 140);
e = 3 * 2 ^ 24;
same ('the exercise, 11 at place 24: the two remainders', [dec2bin(md (e, c), 5), ' ', dec2bin(md (e, p), 3)], ...
      '10001 101');
[t, u, held, place] = two_registers (e, 5, p, 3);
same ('  clocks of each, pattern and place', sprintf ('%d %d %s %d', t, u, dec2bin (held, 3), place), '1 4 011 24');

section ('Fire codes for other b');
designs = {2, '1011', '7 21 15 6'; 3, '1011', '7 35 27 8'; 4, '10011', '15 105 94 11';
           4, '11111', '5 35 24 11'; 5, '100101', '31 279 265 14'};
for k = 1:rows (designs)
  b = designs{k, 1};
  p = bin2dec (designs{k, 2});
  g = times (2 ^ (2 * b - 1) + 1, p);
  n = period (g);
  same (sprintf ('b = %d and p = %s: e, n, k, r', b, designs{k, 2}), [period(p), n, n - degree(g), degree(g)], ...
        designs{k, 3});
  require ('  every burst up to b has its own syndrome', corrects (n, g, b));
end
bad = times (9, 7);
same ('(x^3 + 1)(x^2 + x + 1) and its period', [dec2bin(bad), ' ', jn(period (bad))], '111111 6');
same ('period of x^2 + x + 1', period (7), 3);
pair = times (3, 19);
same ('(x + 1)(x^4 + x + 1), its period and check bits', [dec2bin(pair), ' ', jn([period(pair), degree(pair)])], ...
      '110101 15 5');
require ('  corrects every burst of length 1 or 2', corrects (15, pair, 2));

section ('Bursts longer than the design: right, wrong, flagged, missed');
runs = {7, G7, 2, 3, '0 14 0 0';
        15, G15, 3, 4, '0 60 0 0'; 15, G15, 3, 5, '0 105 15 0';
        35, G35, 3, 4, '0 35 105 0'; 35, G35, 3, 5, '0 105 175 0'; 35, G35, 3, 6, '0 350 210 0';
        35, G35, 3, 7, '0 560 560 0'; 35, G35, 3, 8, '0 1190 1050 0'; 35, G35, 3, 9, '0 2520 1925 35';
        35, G35, 2, 2, '35 0 0 0'; 35, G35, 2, 3, '0 0 70 0'; 35, G35, 2, 4, '0 0 140 0';
        35, G35, 2, 5, '0 35 245 0'; 35, G35, 2, 6, '0 175 385 0'; 35, G35, 2, 7, '0 315 805 0';
        35, G35, 2, 8, '0 630 1610 0'};
for k = 1:rows (runs)
  [n, g, b, len, stated] = runs{k, :};
  same (sprintf ('(%d,%d) correcting up to %d, length %d', n, n - degree (g), b, len), outcomes (n, g, b, len), stated);
end

wrong = '';
for s = shapes (4)
  if (trap (md (s, G35), 35, G35, 3) >= 0)
    wrong = strtrim ([wrong, ' ', dec2bin(s, 4)]);
  end
end
same ('shapes of length 4 that the (35,27) decoder corrects wrongly', wrong, '1001');

section ('The Fire code of the GSM control channel');
c = 2 ^ 23 + 1;
p = 2 ^ 17 + 2 ^ 3 + 1;
x = 2;
for i = 1:17
  x = md (times (x, x), p);
end
require ('x^(2^17) = x modulo x^17 + x^3 + 1', x == 2);
require ('131071 is prime', isprime (131071));
require ('x^17 + x^3 + 1 does not divide x^23 + 1', md (c, p) != 0);
same ('the length 23 x 131071', lcm (23, 131071), 3014633);
g = times (c, p);
same ('check bits, and the shortened word', [degree(g), 184 + degree(g)], '40 224');
same ('bits set to 0 by the shortening', 3014633 - 224, 3014409);
s = burst_syndromes (224, g, 12)(:);
same ('patterns to length 12 at 224 places, and their syndromes', [224 * 2 ^ 11, numel(unique (s(s != 0)))], ...
      '458752 458752');
same ('detected length d = 24 - b for b = 12, 8, 5', 24 - [12, 8, 5], '12 16 19');

section ('Exercises');
same ('bursts up to 4 around 31 positions, and the check bits', [31 * 8, degree(248) + 1], '248 8');
same ('bursts up to 2 around 15 positions with the empty one', 15 * 2 + 1, 31);
require ('the (15,11) code of x^4 + x + 1 does not correct them', ! corrects (15, 19, 2));

printf ("\nAll chapter 54 numbers reproduced.\n");
