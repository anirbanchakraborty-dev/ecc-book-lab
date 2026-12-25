% Reproduce the numbers in chapter 98 of Error Correction Coding, "Case Study: Turbo in 3G and 4G".
%
%   octave --no-window-system --norc --quiet octave/ch98_case_study_turbo_in_3g_and_4g.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch98_case_study_turbo_in_3g_and_4g.py and prints the same lines, which tools/compare-routes.sh
% checks. The simulated error counts are read from the records in data/ch98/. The parameters of the
% standards are those of ETSI TS 125 212 V15.0.0, ETSI TS 136 212 V15.2.1 and CCSDS 131.0-B-5.
%
% Places are counted from 0 in the values and from 1 in the arrays that hold them. All products stay far
% below 2^53, so doubles are exact.

1;

function show (label, value, stated)
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function head (title)
  printf ('== %s\n', title);
end

function out = listed (values, form)
  if (nargin < 2)
    form = '%d';
  end
  out = strtrim (sprintf ([form ' '], values));
end

function out = truth (value)
  if (value)
    out = 'True';
  else
    out = 'False';
  end
end

function rows = records (name)
  folder = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch98');
  rows = dlmread (fullfile (folder, [name '.txt']), ' ', 1, 0);
end

% Table 5.1.3-3 of TS 36.212: the block lengths and f1 and f2 of each.
function [lengths, f] = entries ()
  persistent all_lengths all_f
  if (isempty (all_f))
    text = [ ...
      '3 10 7 12 19 42 7 16 7 18 11 20 5 22 11 24 7 26 41 84 103 90 15 32 9 34 17 108 9 38 21 120 101 84 21 44 ' ...
      '57 46 23 48 13 50 27 52 11 36 27 56 85 58 29 60 33 62 15 32 17 198 33 68 103 210 19 36 19 74 37 76 19 78 ' ...
      '21 120 21 82 115 84 193 86 21 44 133 90 81 46 45 94 23 48 243 98 151 40 155 102 25 52 51 106 47 72 91 110 ' ...
      '29 168 29 114 247 58 29 118 89 180 91 122 157 62 55 84 31 64 17 66 35 68 227 420 65 96 19 74 37 76 41 234 ' ...
      '39 80 185 82 43 252 21 86 155 44 79 120 139 92 23 94 217 48 25 98 17 80 127 102 25 52 239 106 17 48 ' ...
      '137 110 215 112 29 114 15 58 147 118 29 60 59 122 65 124 55 84 31 64 17 66 171 204 67 140 35 72 19 74 ' ...
      '39 76 19 78 199 240 21 82 211 252 21 86 43 88 149 60 45 92 49 846 71 48 13 28 17 80 25 102 183 104 55 954 ' ...
      '127 96 27 110 29 112 29 114 57 116 45 354 31 120 59 610 185 124 113 420 31 64 17 66 171 136 209 420 ' ...
      '253 216 367 444 265 456 181 468 39 80 27 164 127 504 143 172 43 88 29 300 45 92 157 188 47 96 13 28 ' ...
      '111 240 443 204 51 104 51 212 451 192 257 220 57 336 313 228 271 232 179 236 331 120 363 244 375 248 ' ...
      '127 168 31 64 33 130 43 264 33 134 477 408 35 138 233 280 357 142 337 480 37 146 71 444 71 120 37 152 ' ...
      '39 462 127 234 39 158 39 80 31 96 113 902 41 166 251 336 43 170 21 86 43 174 45 176 45 178 161 120 89 182 ' ...
      '323 184 47 186 23 94 47 190 263 480'];
    all_f = reshape (sscanf (text, '%d'), 2, [])';
    all_lengths = [40:8:504, 512:16:1008, 1024:32:2016, 2048:64:6144];
  end
  lengths = all_lengths;
  f = all_f;
end

% Table 2 of TS 25.212: the primes from 7 to 257 with a primitive root of each.
function [primes_used, roots_used] = pairs ()
  persistent p v
  if (isempty (p))
    p = primes (257)(4:end);
    v = [3, 2, 2, 3, 2, 5, 2, 3, 2, 6, 3, 5, 2, 2, 2, 2, 7, 5, 3, 2, 3, 5, 2, 5, 2, 6, 3, 3, 2, 3, 2, 2, 6, 5, 2, ...
         5, 2, 2, 2, 19, 5, 2, 3, 2, 3, 2, 6, 3, 7, 7, 6, 3];
  end
  primes_used = p;
  roots_used = v;
end

% The powers of v modulo p.
function s = powers (v, p)
  s = ones (1, p - 1);
  for j = 2:p - 1
    s(j) = mod (s(j - 1) * v, p);
  end
end

% One encoder: state is s1 s2 s3 with the newest bit first.
function [x, z, states] = encode (message)
  ticks = numel (message) + 3;
  x = [message(:)', 0, 0, 0];
  z = zeros (1, ticks);
  states = zeros (ticks, 3);
  s1 = 0;
  s2 = 0;
  s3 = 0;
  for t = 1:ticks
    back = s2 != s3;
    if (t > ticks - 3)
      x(t) = back;
    end
    w = x(t) != back;
    z(t) = mod (w + s1 + s3, 2);
    s3 = s2;
    s2 = s1;
    s1 = w;
    states(t, :) = [s1, s2, s3];
  end
end

function out = word (bits)
  out = char (bits(:)' + 48);
end

function out = words (states)
  out = strjoin (cellstr (char (states + 48))', ' ');
end

% The rectangle of TS 25.212 for block length k.
function [rows, columns, p, v, order, r] = rectangle (k)
  [primes_used, roots_used] = pairs ();
  middle = k >= 481 && k <= 530;
  if (k <= 159)
    rows = 5;
  elseif (k <= 200 || middle)
    rows = 10;
  else
    rows = 20;
  end
  if (middle)
    at = find (primes_used == 53);
  else
    at = find (k <= rows * (primes_used + 1), 1);
  end
  p = primes_used(at);
  v = roots_used(at);
  if (middle)
    columns = p;
  elseif (k <= rows * (p - 1))
    columns = p - 1;
  elseif (k <= rows * p)
    columns = p;
  else
    columns = p + 1;
  end
  if (rows < 20)
    order = rows - 1:-1:0;
  elseif ((k >= 2281 && k <= 2480) || (k >= 3161 && k <= 3210))
    order = [19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 16, 13, 17, 15, 3, 1, 6, 11, 8, 10];
  else
    order = [19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 10, 8, 13, 17, 3, 1, 16, 6, 15, 11];
  end
  usable = primes_used(mod (p - 1, primes_used) != 0);
  q = [1, usable(1:rows - 1)];
  r = zeros (1, rows);
  r(order + 1) = q;
end

function table = permuted_rows (k)
  [rows, columns, p, v, order, r] = rectangle (k);
  s = powers (v, p);
  u = s(mod (r' * (0:p - 2), p - 1) + 1);
  if (columns == p - 1)
    u = u - 1;
  end
  if (columns >= p)
    u = [u, zeros(rows, 1)];
  end
  if (columns == p + 1)
    u = [u, p * ones(rows, 1)];
    if (k == rows * columns)
      u(rows, [1, p + 1]) = u(rows, [p + 1, 1]);
    end
  end
  table = u(order + 1, :) + columns * order';
end

function out = umts (k)
  out = permuted_rows (k)(:)';
  out = out(out < k);
end

function out = lte (k)
  [lengths, f] = entries ();
  at = find (lengths == k);
  i = 0:k - 1;
  out = mod (f(at, 1) * i + f(at, 2) * i .* i, k);
end

function out = ccsds (k)
  p = [31, 37, 43, 47, 53, 59, 61, 67];
  k2 = k / 8;
  s = 0:k - 1;
  m = mod (s, 2);
  i = floor (s / (2 * k2));
  j = floor (s / 2) - i * k2;
  t = mod (19 * i + 1, 4);
  c = mod (p(mod (t, 8) + 1) .* j + 21 * m, k2);
  out = 2 * (t + 4 * c + 1) - m;
end

function yes = permutation (pi_, k)
  seen = zeros (1, k);
  seen(pi_ + 1) = 1;
  yes = numel (pi_) == k && all (seen);
end

function n = clashes (pi_, units)
  window = numel (pi_) / units;
  banks = sort (reshape (floor (pi_ / window), window, units), 2);
  n = sum (any (diff (banks, 1, 2) == 0, 2));
end

% Blocks of TS 36.212 clause 5.1.2: C, C+, K+, C-, K-, F.
function out = segment (size_)
  lengths = entries ();
  blocks = 1;
  total = size_;
  if (size_ > 6144)
    blocks = ceil (size_ / 6120);
    total = size_ + 24 * blocks;
  end
  at = find (blocks * lengths >= total, 1);
  large = lengths(at);
  small = 0;
  few = 0;
  if (blocks > 1)
    small = lengths(at - 1);
    few = floor ((blocks * large - total) / (large - small));
  end
  out = [blocks, blocks - few, large, few, small, (blocks - few) * large + few * small - total];
end

% Blocks of TS 25.212 clause 4.2.2.2: their number, their length and the fillers.
function out = cut (size_)
  blocks = ceil (size_ / 5114);
  long = max (40, ceil (size_ / blocks));
  out = [blocks, long, blocks * long - size_];
end

% The circular buffer of TS 36.212: the coded bit of every position as 1000 stream + place, or -1.
function [ring, rows] = buffer (k)
  columns = [0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30];
  columns = [columns, columns + 1];
  rows = ceil ((k + 4) / 32);
  size_ = 32 * rows;
  empty = size_ - k - 4;
  read = reshape (columns + 32 * (0:rows - 1)', 1, []);
  first = read - empty;
  last = mod (read + 1, size_) - empty;
  parity = [first + 1000; last + 2000];
  parity([first < 0; last < 0]) = -1;
  first(first < 0) = -1;
  ring = [first, parity(:)'];
end

function out = selected (k, version, wanted)
  [ring, rows] = buffer (k);
  at = rows * (2 * ceil (numel (ring) / (8 * rows)) * version + 2);
  turn = ring([at + 1:end, 1:at]);
  turn = turn(turn >= 0);
  out = turn(mod (0:wanted - 1, numel (turn)) + 1);
end

function out = pair_term (weight, many, k, n, dB)
  out = many * erfc (sqrt (weight * k / n * 10 ^ (dB / 10))) / 2;
end

% The wrong blocks, the light wrong blocks and the blocks of one point.
function [bad, light, blocks] = counts (errors, code, k, dB)
  row = errors(errors(:, 1) == code & errors(:, 2) == k & abs (errors(:, 3) - dB) < 1e-9, :);
  bad = row(5);
  light = row(6);
  blocks = row(7);
end

function out = share (errors, code, k, dB)
  [bad, ~, blocks] = counts (errors, code, k, dB);
  p = bad / blocks;
  out = sprintf ('%.2e %.1e', p, 1.96 * sqrt (p * (1 - p) / blocks));
end

names = {'UMTS', 'LTE'};

head ('One encoder');
[x, z, states] = encode ([1, 0, 1, 0]);
show ('parity bits of 1010', word (z(1:4)), '1100');
show ('registers after each bit', words (states(1:4, :)), '100 010 001 100');
show ('tail inputs and parities', [word(x(5:7)) ' ' word(z(5:7))], '011 101');
show ('registers during the tail', words (states(5:7, :)), '010 001 000');
state = [1, 0, 0];
long = 0;
do
  state = [mod(state(2) + state(3), 2), state(1:2)];
  long = long + 1;
until (isequal (state, [1, 0, 0]))
show ('period of the feedback', listed (long), '7');
show ('coded bits at 40, 5114 and 6144', listed (3 * [40, 5114, 6144] + 12), '132 15354 18444');
k = [40, 5114, 6144];
show ('rates at 40, 5114 and 6144', listed (k ./ (3 * k + 12), '%.4f'), '0.3030 0.3331 0.3331');
k = [40, 6144];
show ('price of the tail at 40 and 6144 in dB', listed (10 * log10 ((3 * k + 12) ./ (3 * k)), '%.4f'), '0.4139 0.0028');
streams = {'x0', 'z1', 'x''0', 'z''1'; 'z0', 'x2', 'z''0', 'x''2'; 'x1', 'z2', 'x''1', 'z''2'};
serial = {'x0', 'z0', 'x1', 'z1', 'x2', 'z2', 'x''0', 'z''0', 'x''1', 'z''1', 'x''2', 'z''2'};
show ('LTE tail streams read column by column give the UMTS order', truth (isequal (streams(:)', serial)), 'True');

head ('The interleaver of UMTS');
[p, v] = pairs ();
good = 0;
for n = 1:numel (p)
  good = good + (numel (unique (powers (v(n), p(n)))) == p(n) - 1);
end
show ('primes of the table and those whose entry is a primitive root', listed ([numel(p), good]), '52 52');
[rows, columns, p, v, order, r] = rectangle (40);
show ('rectangle for 40: R, C, p, v', listed ([rows, columns, p, v]), '5 8 7 3');
show ('numbers r of rows 0 to 4', listed (r), '17 13 11 7 1');
show ('base sequence', listed (powers (3, 7)), '1 3 2 6 4 5');
table = permuted_rows (40);
stated = {'39 35 34 38 36 37 32 33', '25 27 26 30 28 29 24 31', '17 21 20 22 18 19 16 23', '9 11 10 14 12 13 8 15', ...
          '1 5 4 6 2 3 0 7'};
for n = 1:5
  show (sprintf ('row %d of the permuted rectangle', n - 1), listed (table(n, :)), stated{n});
end
show ('first ten places for 40', listed (umts (40)(1:10)), '39 25 17 9 1 35 27 21 11 5');
[rows, columns, p, v] = rectangle (1024);
show ('rectangle for 1024: R, C, p, v, pruned', listed ([rows, columns, p, v, rows * columns - 1024]), '20 52 53 2 16');
good = 0;
pruned = 0;
tested = 0;
free = zeros (1, 3);
steps = zeros (1, 3);
bad = zeros (1, 3);
fits = 0;
same = 0;
for k = 40:5114
  pi_ = umts (k);
  good = good + permutation (pi_, k);
  [rows, columns] = rectangle (k);
  pruned = max (pruned, rows * columns - k);
  if (mod (k, 8) == 0)
    tested = tested + 1;
    for n = 1:3
      c = clashes (pi_, 2 ^ n);
      free(n) = free(n) + (c == 0);
      bad(n) = bad(n) + c;
      steps(n) = steps(n) + k / 2 ^ n;
    end
  end
  if (k == rows * columns)
    for units = 3:floor (k / rows)
      if (mod (k, units * rows) == 0)
        fits = fits + 1;
        same = same + (clashes (pi_, units) == k / units);
      end
    end
  end
end
show ('lengths from 40 to 5114 with a permutation', listed (good), '5075');
show ('largest number of pruned places', listed (pruned), '239');

head ('Why LTE changed the interleaver');
show ('places at step 0 for 40 with four units', listed (umts (40)(1:10:end)), '39 34 36 32');
show ('clashes at 40 with 4 units, UMTS and LTE', listed ([clashes(umts (40), 4), clashes(lte (40), 4)]), '10 0');
show ('LTE places at step 0 for 40 with four units', listed (lte (40)(1:10:end)), '0 30 20 10');
lengths = [40, 1024, 5056];
stated = {'20 10 5', '512 256 128', '2528 1264 632'};
for n = 1:3
  show (sprintf ('steps at %d with 2, 4 and 8 units', lengths(n)), listed (lengths(n) ./ [2, 4, 8]), stated{n});
end
stated = {'18 10 5', '286 247 128', '1220 1102 631'};
for n = 1:3
  pi_ = umts (lengths(n));
  show (sprintf ('steps with a clash at %d, UMTS', lengths(n)), ...
        listed ([clashes(pi_, 2), clashes(pi_, 4), clashes(pi_, 8)]), stated{n});
end
show ('lengths divisible by 8 in UMTS', listed (tested), '635');
show ('of these without a clash for 2, 4 and 8 units', listed (free), '0 0 0');
show ('share of steps with a clash in percent', listed (100 * bad ./ steps, '%.1f'), '61.1 93.9 99.6');
show ('cases of the theorem on full rectangles, tested and true', listed ([fits, same]), '656 656');
[lengths, f] = entries ();
show ('entries of the LTE table', listed ([size(f, 1), lengths(1), lengths(end)]), '188 40 6144');
good = 0;
quiet = 0;
for k = lengths
  pi_ = lte (k);
  good = good + permutation (pi_, k);
  quiet = quiet + (clashes (pi_, 2) + clashes (pi_, 4) + clashes (pi_, 8) == 0);
end
show ('entries that are permutations', listed (good), '188');
show ('entries without a clash for 2, 4 and 8 units', listed (quiet), '188');
show ('entry for 5056', listed (f(lengths == 5056, :)), '39 158');
show ('entries for 40, 1024 and 6144', listed ([f(lengths == 40, :), f(lengths == 1024, :), f(lengths == 6144, :)]), '3 10 31 64 263 480');

head ('Light codewords and error rates');
weights = records ('weights');
for row = weights'
  k = row(2);
  message = zeros (1, k);
  places = row(6:9);
  message(places(places >= 0) + 1) = 1;
  if (row(1))
    pi_ = lte (k);
  else
    pi_ = umts (k);
  end
  [x1, z1] = encode (message);
  [x2, z2] = encode (message(pi_ + 1));
  encoded = sum (x1) + sum (z1) + sum (z2) + sum (x2(k + 1:end));
  show (sprintf ('%s %d, search %d: weight of the recorded message', names{row(1) + 1}, k, row(3)), ...
        listed (encoded), listed (row(4)));
end
lengths = [40, 40, 1024, 1024, 5056, 5056];
stated = {'15 1, 14 1, 13 5, 12 2', '13 1, 12 1, 11 1, 16 2', '27 1, 30 2, 25 1, 28 47', '27 1, 28 2, 29 3, 44 484', ...
          '69 1, 28 1, 28 39', '61 1, 40 1, 60 2486'};
for n = 1:6
  code = mod (n - 1, 2);
  mine = weights(weights(:, 1) == code & weights(:, 2) == lengths(n), 4:5)';
  show (sprintf ('%s %d: smallest weights and messages', names{code + 1}, lengths(n)), ...
        sprintf ('%d %d, ', mine)(1:end - 2), stated{n});
end
errors = records ('errors');
wrong = @(first, k1, second, k2, dB) [counts(errors, first, k1, dB), counts(errors, second, k2, dB)];
blocks = @(code, k, dB) errors(errors(:, 1) == code & errors(:, 2) == k & abs (errors(:, 3) - dB) < 1e-9, 7);
light = @(code, k, dB) errors(errors(:, 1) == code & errors(:, 2) == k & abs (errors(:, 3) - dB) < 1e-9, 6);
show ('wrong blocks at 40 and 4.0 dB, UMTS and LTE, blocks', listed ([wrong(0, 40, 1, 40, 4.0), blocks(0, 40, 4.0)]), ...
      '1104 993 4480000');
show ('wrong blocks at 1024 and 1.0 dB', listed ([wrong(0, 1024, 1, 1024, 1.0), blocks(0, 1024, 1.0)]), ...
      '2050 1765 1680000');
show ('rates at 1024 and 1.0 dB', [share(errors, 0, 1024, 1.0) ' ' share(errors, 1, 1024, 1.0)], ...
      '1.22e-03 5.3e-05 1.05e-03 4.9e-05');
show ('wrong blocks at 1024 and 1.4 dB', listed (wrong (0, 1024, 1, 1024, 1.4)), '56 9');
show ('of these with at most ten wrong bits', listed ([light(0, 1024, 1.4), light(1, 1024, 1.4)]), '54 9');
show ('wrong blocks at 5056 and 0.4 dB', listed ([wrong(0, 5056, 1, 5056, 0.4), blocks(0, 5056, 0.4)]), ...
      '9932 9986 56000');
show ('wrong blocks at 5056 and 0.9 dB', listed ([wrong(0, 5056, 1, 5056, 0.9), blocks(0, 5056, 0.9)]), '41 1 448000');
show ('measured rate of UMTS at 5056 and 0.9 dB', share (errors, 0, 5056, 0.9), '9.15e-05 2.8e-05');
ones_at = {[870, 871, 895, 900], [86, 89, 118, 119]};
lengths = [1024, 5056];
stated = {'34', '50'};
for n = 1:2
  message = zeros (1, lengths(n));
  message(ones_at{n} + 1) = 1;
  [x1, z1] = encode (message);
  [x2, z2] = encode (message(lte (lengths(n)) + 1));
  show (sprintf ('LTE %d: weight for ones at %s', lengths(n), listed (ones_at{n})), ...
        listed (sum (x1) + sum (z1) + sum (z2) + sum (x2(lengths(n) + 1:end))), stated{n});
end
show ('estimate from 40 words of weight 28', sprintf ('%.1e', pair_term (28, 40, 5056, 15180, 0.9)), '3.3e-05');
show ('estimate from the LTE word of weight 40', sprintf ('%.1e', pair_term (40, 1, 5056, 15180, 0.9)), '5.2e-09');
show ('wrong blocks of CCSDS 1784 and LTE 1792 at 0.4 dB', listed (wrong (2, 1784, 1, 1792, 0.4)), '20379 14307');
show ('the same at 0.8 dB', listed (wrong (2, 1784, 1, 1792, 0.8)), '1521 674');
show ('the same at 1.0 dB, blocks', listed ([wrong(2, 1784, 1, 1792, 1.0), blocks(2, 1784, 1.0)]), '58 79 672000');
show ('their light blocks at 1.0 dB', listed ([light(2, 1784, 1.0), light(1, 1792, 1.0)]), '10 67');
show ('rates at 1.0 dB', [share(errors, 2, 1784, 1.0) ' ' share(errors, 1, 1792, 1.0)], ...
      '8.63e-05 2.2e-05 1.18e-04 2.6e-05');
show ('CCSDS 8920 at rate 1/6 and 0.1 dB', share (errors, 3, 8920, 0.1), '8.26e-04 1.2e-04');
show ('LTE 6144 at 0.6 dB', share (errors, 1, 6144, 0.6), '1.40e-03 1.8e-04');
show ('blocks decoded', listed (sum (errors(:, 7))), '39211200');

head ('Code blocks and rate matching');
show ('6145 bits in LTE: C, C+, K+, C-, K-, F', listed (segment (6145)), '2 1 3136 1 3072 15');
show ('6145 bits in UMTS: blocks, length, fillers', listed (cut (6145)), '2 3073 1');
% The rule for all sizes at once: lookup finds the last table length below the need of one block.
lengths = entries ();
sizes = 40:100000;
c = ones (size (sizes));
c(sizes > 6144) = ceil (sizes(sizes > 6144) / 6120);
total = sizes + 24 * c .* (c > 1);
at = lookup (lengths, ceil (total ./ c) - 1) + 1;
large = lengths(at);
small = [39, lengths](at);
few = floor ((c .* large - total) ./ (large - small)) .* (c > 1);
fill = (c - few) .* large + few .* small - total;
show ('sizes from 40 to 100000 that keep the filler rule', listed (sum (fill >= 0 & fill < large - small)), '99961');
show ('most fillers in LTE', listed (max (fill)), '63');
[ring, rows] = buffer (40);
show ('buffer for 40: rows, positions, empty', listed ([rows, numel(ring), sum(ring < 0)]), '2 192 60');
show ('starting positions of the four versions', ...
      listed (rows * (2 * ceil (numel (ring) / (8 * rows)) * (0:3) + 2)), '4 52 100 148');
show ('empty positions leave every coded bit once', ...
      truth (isequal (sort (ring(ring >= 0)), [0:43, 1000:1043, 2000:2043])), 'True');
stated = {'42 19 19 38', '9 35 36 8', '16 32 32 15', '44 18 18 40'};
totals = {'80', '113', '132', '132'};
seen = [];
for version = 0:3
  part = selected (40, version, 80);
  seen = union (seen, part);
  stream = floor (part / 1000);
  show (sprintf ('version %d, 80 bits: bits of the streams, message bits among them', version), ...
        listed ([sum(stream == 0), sum(stream == 1), sum(stream == 2), sum(part < 40)]), stated{version + 1});
  show (sprintf ('version %d, 80 bits: different bits sent so far', version), listed (numel (seen)), totals{version + 1});
end
part = selected (40, 0, 80);
show ('message bits missing from version 0', listed (setdiff (0:39, part)), '12 28');
show ('first five bits of version 0', strtrim (sprintf ('d%d:%d ', [floor(part(1:5) / 1000); mod(part(1:5), 1000)])), ...
      'd0:20 d0:4 d0:36 d0:16 d0:0');

head ('The code of deep space');
lengths = [1784, 3568, 7136, 8920];
stated = {'3576 5364 7152 10728', '7144 10716 14288 21432', '14280 21420 28560 42840', '17848 26772 35696 53544'};
for n = 1:4
  k = lengths(n);
  show (sprintf ('permutation for %d', k), truth (permutation (ccsds (k) - 1, k)), 'True');
  show (sprintf ('lengths n for %d at 1/2, 1/3, 1/4, 1/6', k), listed ((k + 4) * [2, 3, 4, 6]), stated{n});
end
k = [1784, 8920];
show ('loss from the tail at 1784 and 8920 in dB', listed (10 * log10 ((k + 4) ./ k), '%.4f'), '0.0097 0.0019');

head ('Examples and exercises');
[~, ~, ~, ~, order, r] = rectangle (1024);
show ('first five places read at 1024', listed (umts (1024)(1:5)), '988 468 728 208 0');
show ('numbers r of these rows', listed (r(order(1:5) + 1)), '1 7 11 17 19');
places = lte (5056)(1:632:end);
show ('places of eight units at step 0 for 5056 in LTE', listed (places), '0 4424 3792 3160 2528 1896 1264 632');
show ('their banks', listed (floor (places / 632)), '0 7 6 5 4 3 2 1');
[x, z, states] = encode ([1, 1, 0, 1]);
show ('message 1101: parities, tail inputs, tail parities', [word(z(1:4)) ' ' word(x(5:7)) ' ' word(z(5:7))], ...
      '1001 001 011');
show ('registers for 1101', words (states), '100 110 111 111 011 001 000');
[rows, columns, p] = rectangle (480);
[rows1, columns1, p1] = rectangle (481);
show ('rectangles for 480 and 481: R, C, p, pruned', ...
      listed ([rows, columns, p, rows * columns - 480, rows1, columns1, p1, rows1 * columns1 - 481]), ...
      '20 24 23 0 10 53 53 49');
banks = floor (reshape (umts (480), 120, 4) / 120);
crowd = max ([sum(banks == 0, 2), sum(banks == 1, 2), sum(banks == 2, 2), sum(banks == 3, 2)], [], 2);
show ('units on the busiest bank at 480, least and most', listed ([min(crowd), max(crowd)]), '4 4');
places = lte (40)(2:8:end);
show ('LTE places at 40 with five units, step 1', listed (places), '13 37 21 5 29');
show ('their banks', listed (floor (places / 8)), '1 4 2 0 3');
show ('12250 bits in LTE: C, C+, K+, C-, K-, F', listed (segment (12250)), '3 1 4160 2 4096 30');
show ('12250 bits in UMTS: blocks, length, fillers', listed (cut (12250)), '3 4084 2');
show ('CCSDS places 1 and 2 for 1784', listed (ccsds (1784)(1:2)), '4 171');
printf ('All chapter 98 numbers reproduced.\n');
