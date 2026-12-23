% Reproduce every number in chapter 55 of Error Correction Coding,
% "Interleaving", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch55_interleaving.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch55_interleaving.py and prints the
% same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A slot is a place in the transmitted stream, counted from 0 in the
% order of sending. A polynomial over GF(2) is a whole number whose bit i is the
% coefficient of x^i, held in a double, which is exact below 2^53. No word here
% is longer than 28 positions, and the syndromes of longer words come from
% clocking the register, which has at most 24 stages.
1;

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
  d = numel (dec2bin (v)) - 1;
end

% The words of a row vector as strings of n bits, separated by spaces.
function s = words (v, n)
  s = strjoin (arrayfun (@(w) dec2bin (w, n), v, 'UniformOutput', false), ' ');
end

function a = md (a, g)
  r = degree (g);
  while (a >= 2 ^ r)
    a = bitxor (a, g * 2 ^ (degree (a) - r));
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

% g(x^i)
function o = spread (g, i)
  j = find (bitget (g, 1:degree (g) + 1)) - 1;
  o = sum (2 .^ (i * j));
end

function w = encode (m, g)
  w = m * 2 ^ degree (g);
  w = w + md (w, g);
end

% Do all cyclic bursts of length 1 to longest have different nonzero syndromes?
function ok = corrects (n, g, longest)
  row = arrayfun (@(s) md (s, g), 1:2:(2 ^ longest - 1));
  s = zeros (n, numel (row));
  for i = 1:n
    s(i, :) = row;
    row = tick (row, g);
  end
  s = s(:);
  ok = all (s != 0) && numel (unique (s)) == numel (s);
end

function b = burst_limit (n, g)
  b = 0;
  while (corrects (n, g, b + 1))
    b = b + 1;
  end
end

% Slots of one row of a block interleaver.
function s = row_slots (n, depth)
  s = (0:n - 1) * depth;
end

% Where the symbols that enter in the given slots leave the interleaver.
function u = branch_slot (t, I, M)
  u = t + mod (t, I) * M * I;
end

function s = word_slots (n, I, M, start)
  if (nargin < 4)
    start = 0;
  end
  s = sort (branch_slot (start + (0:n - 1), I, M));
end

% The largest number of the given slots that one window of this length holds.
function h = most_hits (slots, burst)
  gap = slots(:)' - slots(:);              % entry (a, b) is slot b minus slot a
  h = max (sum (gap >= 0 & gap < burst, 2));
end

% The longest burst that hits a word at most t times.
function b = longest_burst (slots, t, top)
  b = 0;
  for k = 1:top
    if (most_hits (slots, k) <= t)
      b = k;
    end
  end
end

% Probability of two or more errors in n bits that are depth slots apart.
function p = failure (depth, n, b, r, p_good, p_bad)
  bad = b / (b + r);
  fade = (1 - b - r) ^ depth;
  to_bad = bad * (1 - fade);
  stay = bad + (1 - bad) * fade;
  step = [1 - to_bad, to_bad; 1 - stay, stay];
  hit = [p_good, p_bad];
  state = [1 - bad, bad; 0, 0];            % row: errors so far, column: state
  for k = 1:n
    if (k > 1)
      state = state * step;
    end
    state = [state(1, :) .* (1 - hit); state(2, :) .* (1 - hit) + state(1, :) .* hit];
  end
  p = 1 - sum (state(:));
end

function w = worst (depth, step, n)
  w = 0;
  for s = 0:step - 1
    w = max (w, max (accumarray (mod ((s:step:depth * n - 1)', depth) + 1, 1)));
  end
end

function n = rows_of (m)
  n = size (m, 1);
end

function main ()
  G7 = bin2dec ('11101');          % the (7,3) code, bursts up to 2
  H7 = bin2dec ('1011');           % the (7,4) Hamming code
  G15 = bin2dec ('1111001');       % the (15,9) code, bursts up to 3
  FIRE = bin2dec ('101101011');    % the (35,27) Fire code, bursts up to 3

  section ('Four Hamming words and one burst');
  same ('in order: most wrong bits in one word, burst of 4', most_hits (0:6, 4), 4);
  rows = row_slots (7, 4);
  same ('by columns: slots of the first word', rows, '0 4 8 12 16 20 24');
  same ('by columns: most wrong bits in one word, burst of 4', most_hits (rows, 4), 1);
  same ('the same for a burst of 5', most_hits (rows, 5), 2);
  same ('slot 17 holds row, column', [mod(17, 4), floor(17 / 4)], '1 4');

  section ('The burst rule, on every small array');
  ok = true;
  for depth = 1:8
    for n = 2:10
      slots = row_slots (n, depth);
      for l = 1:n - 1
        ok = ok && most_hits (slots, depth * l) == l;
        ok = ok && most_hits (slots, depth * l + 1) == l + 1;
      end
    end
  end
  require ('i*l slots hold l symbols of a word, one slot more holds l+1', ok);

  section ('One long cyclic code');
  same ('g(x^3) for the (7,3) code', dec2bin (spread (G7, 3), 13), '1001001000001');
  for i = 1:5
    g = spread (G7, i);
    same (sprintf ('(7,3) to depth %d: length, check bits, burst limit', i), ...
          [period(g), degree(g), burst_limit(7 * i, g)], [7 * i, 4 * i, 2 * i]);
  end
  for i = 1:5
    g = spread (H7, i);
    same (sprintf ('(7,4) to depth %d: length, check bits, burst limit', i), ...
          [period(g), degree(g), burst_limit(7 * i, g)], [7 * i, 3 * i, i]);
  end
  g = spread (G15, 4);
  same ('(15,9) to depth 4: length, check bits, burst limit', ...
        [period(g), degree(g), burst_limit(60, g)], '60 24 12');
  same ('bursts of length 12 or less on 60 places', 60 * 2 ^ 11, 122880);
  g = spread (FIRE, 2);
  same ('(35,27) to depth 2: length, check bits, burst limit', ...
        [period(g), degree(g), burst_limit(70, g)], '70 16 6');
  same ('syndromes used by (7,3) to depth 3, of 4096', 1 + 21 * 2 ^ 5, 673);
  g = spread (G7, 3);
  code = arrayfun (@(m) encode (m, G7), 0:7);
  wide = arrayfun (@(w) spread (w, 3), code);        % a word with two empty slots after each bit
  ok = true;
  for a = wide
    for b = wide
      for c = wide
        ok = ok && md (4 * a + 2 * b + c, g) == 0;
      end
    end
  end
  require ('all 512 arrays of three (7,3) words are multiples of g(x^3)', ok);

  section ('What the depth does not change');
  code = arrayfun (@(m) encode (m, H7), 0:15);
  same ('minimum distance of the (7,4) code', ...
        min (sum (dec2bin (code(2:end), 7) == '1', 2)), 3);
  pairs = nchoosek (0:27, 2);
  same ('pairs of wrong slots among 28', rows_of (pairs), 378);
  same ('pairs that fall in one word, by columns', ...
        sum (mod (pairs(:, 1), 4) == mod (pairs(:, 2), 4)), 84);
  same ('pairs that fall in one word, in order', ...
        sum (floor (pairs(:, 1) / 7) == floor (pairs(:, 2) / 7)), 84);

  section ('Bursts beyond the guarantee, depth 4, one error per word');
  stated = {'2 2', '4 4', '8 0', '16 4', '32 6', '64 9', '128 0', '256 9'};
  for len = 3:10
    good = 0;
    total = 2 ^ (len - 2);
    for middle = 0:total - 1
      shape = 1 + 2 * middle + 2 ^ (len - 1);
      wrong = find (bitget (shape, 1:len)) - 1;
      good = good + (max (accumarray (mod (wrong', 4) + 1, 1)) <= 1);
    end
    same (sprintf ('burst shapes of length %d, and those repaired', len), ...
          [total, good], stated{len - 2});
  end

  section ('A channel with memory');
  b = 0.01; r = 0.09; p_good = 0.001; p_bad = 0.1;
  bad = b / (b + r);
  average = (1 - bad) * p_good + bad * p_bad;
  same ('average bit error probability', sprintf ('%.4f', average), '0.0109');
  depths = [1, 4, 8, 16, 32, 64];
  stated = {'0.01240', '0.00792', '0.00529', '0.00341', '0.00257', '0.00241'};
  for k = 1:6
    p = failure (depths(k), 7, b, r, p_good, p_bad);
    same (sprintf ('word failure at depth %d', depths(k)), sprintf ('%.5f', p), stated{k});
  end
  independent = 1 - (1 - average) ^ 7 - 7 * average * (1 - average) ^ 6;
  same ('word failure with independent errors', sprintf ('%.5f', independent), '0.00241');
  same ('ratio of the first and the last', ...
        sprintf ('%.1f', failure (1, 7, b, r, p_good, p_bad) / failure (64, 7, b, r, p_good, p_bad)), '5.1');
  same ('probability that a bad slot follows a bad one', sprintf ('%.2f', 1 - r), '0.91');
  same ('0.9 to the power 32', sprintf ('%.3f', 0.9 ^ 32), '0.034');

  section ('Delay and memory of the block interleaver');
  ok = true;
  for i = 1:8
    for n = 2:10
      [c, a] = meshgrid (0:n - 1, 0:i - 1);
      into = a * n + c;
      out = c * i + a;
      wait = max ((into - out)(:));
      ok = ok && wait == max ((out - into)(:)) && wait == (i - 1) * (n - 1);
      leave = out + wait;
      for now = 4 * i * n:5 * i * n - 1
        held = 0;
        for q = 0:5
          held = held + sum ((into + q * i * n <= now & now < leave + q * i * n)(:));
        end
        ok = ok && held == wait;
      end
    end
  end
  require ('smallest delay and symbols held are both (i-1)(n-1)', ok);
  same ('depth 4, length 7: delay of one side, of both', [3 * 6, 2 * 3 * 6], '18 36');

  section ('The convolutional interleaver');
  same ('I=4, M=1: slots of the word that enters in slots 0 to 3', ...
        word_slots (4, 4, 1), '0 5 10 15');
  same ('I=3, M=2: slots of the word that enters in slots 0 to 5', ...
        word_slots (6, 3, 2), '0 3 7 10 14 17');
  ok = true;
  one = true;
  many = true;
  for I = 2:7
    for M = 1:5
      N = I * M;
      t = 0:5 * I * N - 1;
      u = branch_slot (t, I, M);
      ok = ok && numel (unique (u)) == numel (u) && all (mod (u, I) == mod (t, I));
      ok = ok && all (u + (I - 1 - mod (u, I)) * N == t + (I - 1) * N);
      slots = word_slots (I, I, M);
      for l = 1:I - 1
        one = one && most_hits (slots, l * (N + 1)) == l;
        one = one && most_hits (slots, l * (N + 1) + 1) == l + 1;
      end
      for c = 2:M
        slots = word_slots (c * I, I, M);
        for k = 1:c
          many = many && most_hits (slots, I * k) == k;
          many = many && (k == c || most_hits (slots, I * k + 1) == k + 1);
        end
      end
    end
  end
  require ('no slot is used twice and the total delay is (I-1)IM', ok);
  require ('words of I symbols: the limit is l(IM+1) slots', one);
  require ('words of cI symbols, 1<c<=M: the limit is It slots for t<c', many);
  same ('I=4, M=1, word that starts on branch 1', word_slots (4, 4, 1, 1), '4 5 10 15');
  slots = word_slots (7, 7, 1);
  same ('I=7, M=1: slots of a Hamming word', slots, '0 8 16 24 32 40 48');
  same ('its burst limit with one error per word', longest_burst (slots, 1, 39), 8);
  same ('block to depth 8 and I=7, M=1: symbols held, both sides', ...
        [2 * 7 * 6, 7 * 6], '84 42');
  ok = true;
  for n = 2:60
    for M = 1:20
      ok = ok && 4 * sum ((0:n - 1) * M) == 2 * ((n * M + 1) - 1) * (n - 1);
    end
  end
  require ('n branches hold half of the block with the same limit, n<=60, M<=20', ok);

  section ('The outer interleaver of digital television');
  I = 12; M = 17;
  slots = word_slots (204, I, M);
  gaps = diff (slots);
  same ('I times M', I * M, 204);
  same ('cells on one side', sum ((0:I - 1) * M), 1122);
  same ('cells on both sides, and the total delay in bytes', ...
        [2 * 1122, (I - 1) * I * M], '2244 2244');
  same ('smallest gap and number of larger gaps', [min(gaps), sum(gaps > 12)], '12 11');
  same ('largest gap', max (gaps), 13);
  same ('slots from the first byte to the last', slots(end) - slots(1) + 1, 2448);
  most = longest_burst (slots, 8, 199);
  same ('longest burst with at most 8 bytes per word, in bytes, in bits', ...
        [most, 8 * most], '96 768');
  same ('a block to depth 12 holds, on both sides', 2 * 11 * 203, 4466);
  same ('the ratio', sprintf ('%.4f', 2244 / 4466), '0.5025');

  section ('Crossed codes of the compact disc');
  delays = 4 * (0:27);
  same ('longest delay in frames', max (delays), 108);
  same ('lost code words of the inner code that leave 4 symbols', ...
        longest_burst (delays, 4, 99), 16);
  same ('symbols hit by 17 lost words', most_hits (delays, 17), 5);
  % The last delay section spreads each inner word over two frames.
  same ('lost frames that leave 4 symbols', longest_burst (delays, 4, 99) - 1, 15);
  same ('bits in 15 frames of 32 bytes', 15 * 32 * 8, 3840);

  section ('Example: a burst of six bits');
  rows = arrayfun (@(m) encode (m, G7), [5, 6, 3]);
  same ('the three words', words (rows, 7), '1010011 1101001 0111010');
  sent = reshape (dec2bin (rows, 7), 1, 21);
  same ('sent by columns', sent, '110011101011000101110');
  got = sent;
  hurt = [9, 10, 12, 13, 14] + 1;
  got(hurt) = char ('0' + '1' - got(hurt));
  same ('received', got, '110011101101111101110');
  back = bin2dec (reshape (got, 3, 7))';
  same ('read by rows', words (back, 7), '1011111 1100101 0111110');
  same ('errors by rows', words (bitxor (back, rows), 7), '0001100 0001100 0000100');
  g = spread (G7, 3);
  s = md (bin2dec (got), g);
  same ('syndrome of the long word', dec2bin (s, 12), '110111000000');
  clocks = 0;
  while (s >= 64)
    s = tick (s, g);
    clocks = clocks + 1;
  end
  same ('clocks until the six upper stages are 0, and the pattern', ...
        sprintf ('%d %s', clocks, dec2bin (s, 6)), '15 110111');
  same ('position of the last wrong bit', 21 - clocks, 6);

  section ('Example: a code for a burst of 40 bits');
  same ('block (15,11), depth 40: length, message, both delays', ...
        [15 * 40, 40 * 11, 2 * 39 * 14], '600 440 1092');
  M = ceil (39 / 15);
  same ('15 branches: M, burst limit, total delay', [M, 15 * M + 1, 15 * 14 * M], '3 46 630');
  same ('block with the limit 46: total delay', 2 * 45 * 14, 1260);

  section ('Example: an error in every eighth slot');
  depths = [7, 8, 9, 12];
  hits = [1, 7, 1, 4];
  apart = [8, 1, 8, 2];
  for k = 1:4
    d = depths(k);
    same (sprintf ('depth %d: most wrong bits in one Hamming word', d), worst (d, 8, 7), hits(k));
    same (sprintf ('depth %d: columns between them', d), 8 / gcd (8, d), apart(k));
  end

  section ('Example: an encoder that needs no array');
  word = dec2bin (encode (bin2dec ('110011101'), spread (G7, 3)), 21);
  same ('message and check bits', [word(1:9), ' ', word(10:21)], '110011101 011000101110');
  same ('the word sent in the first example', word, sent);

  section ('Exercises');
  same ('depth 7 of (15,9): length, check bits, limit', 7 * [15, 6, 3], '105 42 21');
  same ('limit found by search at depth 2, 3', ...
        [burst_limit(30, spread (G15, 2)), burst_limit(45, spread (G15, 3))], '6 9');
  same ('burst of 12: (7,4) to depth 12, length and message', 12 * [7, 4], '84 48');
  same ('burst of 12: (7,3) to depth 6, length and message', 6 * [7, 3], '42 18');
  same ('depth 5, length 255: held on one side', 4 * 254, 1016);
  same ('depth 5, length 255: total delay', 2 * 4 * 254, 2032);
  sent = 4 * (0:6) + 3 - (3 * 7 + (0:6)) + 18;
  same ('last row of the example: mean wait at each side', ...
        sprintf ('%d %d', mean (sent), mean (36 - sent)), '9 27');
  same ('I=5, M=3: cells on one side, total delay', [sum(3 * (0:4)), 4 * 15], '30 60');
  same ('limits: words of 5, one error, and of 15, two errors', ...
        [longest_burst(word_slots (5, 5, 3), 1, 59), ...
         longest_burst(word_slots (15, 5, 3), 2, 59)], '16 10');
  require ('depth 2 and then depth 3 is depth 6', ...
           spread (spread (G7, 2), 3) == spread (G7, 6));
  most = longest_burst (2 * (0:27), 4, 59);
  same ('disc delays halved: lost inner words, lost frames', [most, most - 1], '8 7');

  printf ("\nAll chapter 55 numbers reproduced.\n");
end

main ();
