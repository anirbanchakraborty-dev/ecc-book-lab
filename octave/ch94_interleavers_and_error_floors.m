% Reproduce the numbers in chapter 94 of Error Correction Coding, "Interleavers and Error Floors".
%
%   octave --no-window-system --norc --quiet octave/ch94_interleavers_and_error_floors.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch94_interleavers_and_error_floors.py and prints the same lines, which tools/compare-routes.sh
% checks. The permutations found by a search, the light code words and the simulated error rates are read
% from the records in data/ch94/.
%
% The encoder is the one of chapter 93, with feedback 1 + D + D^2 and parity 1 + D^2. In a permutation,
% order(t + 1) is the message bit that the second encoder reads at place t, both counted from 0.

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

function s = listed (values, form)
  if (nargin < 2)
    form = '%.0f';
  end
  s = strjoin (arrayfun (@(v) sprintf (form, v + 0), values(:).', 'UniformOutput', false), ' ');
end

function s = rows_listed (table)
  s = strjoin (arrayfun (@(i) listed (table(i, :)), 1:rows (table),'UniformOutput', false), ', ');
end

function s = digits (bits)
  s = char (bits + '0');
end

function s = truth (value)
  if (value)
    s = 'True';
  else
    s = 'False';
  end
end

function out = records (name)
  here = fileparts (mfilename ('fullpath'));
  out = dlmread (fullfile (here, '..', 'data', 'ch94', [name '.txt']), ' ', 1, 0);
end

function place = places (order)
  place = zeros (1, numel (order));
  place(order + 1) = 0:numel (order) - 1;
end

function bits = message (k, ones_at)
  bits = zeros (1, k);
  bits(ones_at + 1) = 1;
end

function [parity, tail] = encode (bits)
  % one message in each row, all encoded at the same time
  [n, k] = size (bits);
  parity = zeros (n, k + 2);
  tail = zeros (n, 2);
  newer = zeros (n, 1);
  older = zeros (n, 1);
  for t = 1:k + 2
    if (t <= k)
      u = bits(:, t);
    else
      u = mod (newer + older, 2);
      tail(:, t - k) = u;
    end
    w = mod (u + newer + older, 2);
    parity(:, t) = mod (w + older, 2);
    older = newer;
    newer = w;
  end
end

function v = added (bits)
  [parity, tail] = encode (bits);
  v = sum (parity, 2) + sum (tail, 2);
end

function v = weight (bits, order)
  v = sum (bits, 2) + added (bits) + added (bits(:, order + 1));
end

function v = pair_ones (d, r)
  a = floor (d / 3);
  q = floor (r / 3);
  rest = mod (r, 3);
  if (mod (d, 3) == 0)
    v = 2 * a + 2;
  elseif (mod (d, 3) == 1)
    v = 2 * a + 2 * q + 3 + rest;
  else
    v = 2 * a + 2 * q + 5 + (rest == 2);
  end
end

function v = one_ones (r)
  v = 2 * floor (r / 3) + 4 + (mod (r, 3) > 0);
end

function v = pairs_sum (k, c)
  a = 1:c - 1;
  v = sum ((k - 3 * a) .* (k - 3 * (c - a))) / (k * (k - 1) / 2);
end

function v = crossed (k)
  disjoint = (k - 3) * (k - 4) / 2 - (k - 6);
  v = 16 * disjoint * disjoint / (k * (k - 1) * (k - 2) * (k - 3));
end

function n = count_crossed (order)
  k = numel (order);
  place = places (order);
  n = 0;
  for i = 1:k - 3
    j = setdiff (i + 1:k - 3, i + 3);
    one = abs (place(i) - place(j)) == 3 & abs (place(i + 3) - place(j + 3)) == 3;
    two = abs (place(i) - place(j + 3)) == 3 & abs (place(i + 3) - place(j)) == 3;
    n = n + sum (one | two);
  end
end

function sums = returning_sums (order, most)
  k = numel (order);
  place = places (order);
  sums = [];
  for a = 1:most
    d = abs (place(3 * a + 1:k) - place(1:k - 3 * a));
    sums = [sums, a + d(mod (d, 3) == 0) / 3];
  end
end

function order = qpp (k, f1, f2)
  t = 0:k - 1;
  order = mod (f1 * t + f2 * t .^ 2, k);
end

function good = qpp_rule (k, f1, f2)
  good = true;
  for p = unique (factor (k))
    if (p == 2 && mod (k, 4) == 2)
      good = good && mod (f1 + f2, 2) == 1;
    else
      good = good && mod (f1, p) != 0 && mod (f2, p) == 0;
    end
  end
end

function order = arp (k, period, p, shifts)
  t = 0:k - 1;
  order = mod (p * t + shifts(mod (t, period) + 1), k);
end

function yes = is_permutation (order)
  yes = numel (unique (order)) == numel (order);
end

function n = clashes (order, w)
  need = sort (floor (reshape (order, w, []) / w), 2);
  n = sum (any (diff (need, 1, 2) == 0, 2));
end

function v = word_error (w, db)
  v = erfc (sqrt (w * 1024 / 3080 * 10 ^ (db / 10))) / 2;
end

function found = light (i)
  part = records ('spectrum');
  part = part(part(:, 1) == i, :);
  found = part(part(:, 3) == 4 | part(:, 4) > 4, 4:6);
end

function [block, bit] = estimates (i, db)
  if (i == 0)
    c = (2:12).';
    found = [2 * ones(11, 1), 6 + 2 * c, arrayfun(@(v) pairs_sum (1024, v), c)];
  else
    found = light (i);
  end
  each = found(:, 3) .* word_error (found(:, 2), db);
  block = sum (each);
  bit = sum (each .* found(:, 1)) / 1024;
end

function v = measured (row)
  n = row(3);
  p = row(5) / n;
  spread = (row(6) - row(4) ^ 2 / n) / (n - 1);
  v = [p, 1.96 * sqrt(p * (1 - p) / n), row(4) / n / 1024, 1.96 * sqrt(spread / n) / 1024];
end

K = 1024;
names = {'new', 'random', 'spread', 'QPP'};
small_qpp = [0, 7, 10, 9, 4, 11, 14, 13, 8, 15, 2, 1, 12, 3, 6, 5];
small_random = [14, 3, 8, 10, 13, 5, 7, 0, 4, 15, 6, 2, 9, 1, 11, 12];
saved = records ('orders');
random_order = saved(1, 3:end);
spread_order = saved(2, 3:end);
lte = qpp (K, 31, 64);
spectrum = records ('spectrum');

head ('Two orders for one message');
bits = message (8, [0, 3]);
show ('message', digits (bits), '10010000');
two = {'A', [5, 2, 1, 7, 3, 4, 8, 6], '00100100 1111000000 00, 0011110000 00, weight 10';
       'B', [5, 2, 1, 7, 3, 8, 4, 6], '00100010 1111000000 00, 0011100001 11, weight 12'};
for n = 1:2
  order = two{n, 2} - 1;
  read = bits(order + 1);
  [p1, t1] = encode (bits);
  [p2, t2] = encode (read);
  value = sprintf ('%s %s %s, %s %s, weight %d', digits (read), digits (p1), digits (t1), digits (p2), digits (t2), weight (bits, order));
  show (['order ' two{n, 1}], value, two{n, 3});
end

head ('The ones that one encoder adds');
tested = 0;
right = 0;
singles = 0;
for k = 2:20
  singles = singles + sum (added (eye (k)) == arrayfun (@one_ones, (k - 1:-1:0).'));
  at = nchoosek (0:k - 1, 2);
  n = rows (at);
  bits = zeros (n, k);
  bits(sub2ind ([n, k], (1:n).', at(:, 1) + 1)) = 1;
  bits(sub2ind ([n, k], (1:n).', at(:, 2) + 1)) = 1;
  tested = tested + n;
  right = right + sum (added (bits) == arrayfun (@pair_ones, at(:, 2) - at(:, 1), k - 1 - at(:, 2)));
end
show ('pairs in blocks of 2 to 20 bits, tested and right', listed ([tested, right]), '1330 1330');
show ('single ones in the same blocks, right', listed (singles), '209');
after = {0, '3 5 4 5 7 6 7 9 8'; 1, '4 5 4 6 7 6 8 9 8'; 2, '5 6 4 7 8 6 9 10 8'; 6, '7 9 4 9 11 6 11 13 8'};
for n = 1:4
  show (sprintf ('distances 1 to 9, %d places after the last one', after{n, 1}),
        listed (arrayfun (@(d) pair_ones (d, after{n, 1}), 1:9)), after{n, 2});
end

head ('Random permutations');
drawn = records ('pairs');
cases = {64, '1.846 3.510 4.997', '1.840 3.511 4.998', '0.1538';
         256, '1.961 3.876 5.744', '1.964 3.876 5.748', '0.1407';
         1024, '1.990 3.969 5.936', '1.993 3.968 5.928', '0.1354';
         4096, '1.998 3.992 5.984', '1.993 3.994 5.988', '0.1354'};
for n = 1:4
  k = cases{n, 1};
  part = drawn(drawn(:, 1) == k, :);
  show (sprintf ('k = %d, a + b = 2 to 4, expected', k), listed (arrayfun (@(c) pairs_sum (k, c), 2:4), '%.3f'), cases{n, 2});
  show (sprintf ('k = %d, a + b = 2 to 4, mean of %d permutations', k, part(1, 2)), listed (part(1:3, 4) ./ part(1:3, 2), '%.3f'), cases{n, 3});
  show (sprintf ('k = %d, share with none for a + b = 2', k), sprintf ('%.4f', part(1, 5) / part(1, 2)), cases{n, 4});
end
show ('exp(-expected) at k = 1024', sprintf ('%.4f', exp (-pairs_sum (K, 2))), '0.1367');
lightest = records ('lightest');
values = unique (lightest(:, 2)).';
show ('100 permutations, lowest weight and how many have it',
      strjoin (arrayfun (@(w) sprintf ('%d: %d', w, sum (lightest(:, 2) == w)), values, 'UniformOutput', false), ', '),
      '9: 7, 10: 76, 11: 2, 12: 15');

head ('S-random permutations');
searches = records ('search');
stated = {'566 of 1000', '141 of 1000', '557 of 100000', '37 of 100000', '12 of 1000000', '0 of 1000000'};
for n = 1:rows (searches)
  show (sprintf ('S = %d, searches that finish', searches(n, 1)), sprintf ('%d of %d', searches(n, 3), searches(n, 2)), stated{n});
end
show ('square root of 512', sprintf ('%.1f', sqrt (K / 2)), '22.6');
show ('searches started for S = 20', listed (saved(2, 2)), '12083');
show ('permutation', truth (is_permutation (spread_order)), 'True');
show ('smallest difference between numbers at most 20 places apart',
      listed (min (arrayfun (@(d) min (abs (spread_order(d + 1:K) - spread_order(1:K - d))), 1:20))), '21');
show ('lowest weight of a pair that returns twice, S = 20', listed (6 + 2 * (1 + ceil (21 / 3))), '22');
sums = returning_sums (spread_order, 12);
show ('pairs that return twice with the smallest a + b', sprintf ('a + b = %d, %d pairs', min (sums), sum (sums == min (sums))), 'a + b = 8, 11 pairs');
show ('smallest a + b for the random permutation', listed (min (returning_sums (random_order, 12))), '3');
stated = {'2 11 1, 2 12 3, 2 14 4, 2 16 6, 3 17 1, 2 18 13, 3 19 3, 5 19 1, 2 20 13, 3 20 1, 4 20 7', '4 20 9, 2 22 11, 4 22 17'};
for i = 1:2
  part = spectrum(spectrum(:, 1) == i & spectrum(:, 3) == 64, :);
  show (sprintf ('%s, complete up to %d, ones, weight, number', names{i + 1}, part(1, 2)), rows_listed (part(:, 4:6)), stated{i});
end

head ('Two crossed pairs');
[~, where] = sort (perms (0:7), 2);          % the places of the 8 bits for every order
total = 0;
for i = 1:4
  for j = setdiff (i + 1:5, i + 3)
    one = abs (where(:, i) - where(:, j)) == 3 & abs (where(:, i + 3) - where(:, j + 3)) == 3;
    other = abs (where(:, i) - where(:, j + 3)) == 3 & abs (where(:, i + 3) - where(:, j)) == 3;
    total = total + sum (one | other);
  end
end
show ('k = 8, mean over all 40320 orders and formula', sprintf ('%.6f %.6f', total / rows (where), crossed (8)), '0.609524 0.609524');
show ('formula at k = 64, 1024 and 16384', listed (arrayfun (@crossed, [64, 1024, 16384]), '%.3f'), '3.295 3.953 3.997');
show ('messages with two crossed pairs, random, spread and QPP',
      listed ([count_crossed(random_order), count_crossed(spread_order), count_crossed(lte)]), '4 9 0');
at = [12, 15, 780, 783];
place = places (spread_order);
show ('one word, places of its ones in the second encoder', listed (place(at + 1) + 1), '668 635 638 665');
show ('its weight', listed (weight (message (K, at), spread_order)), '20');

head ('Quadratic permutation polynomials');
tested = 0;
found = 0;
right = 0;
for k = 2:64
  t = 0:k - 1;
  for f1 = 0:k - 1
    is_one = all (sort (mod (f1 * t + t.' * t .^ 2, k), 2) == t, 2);
    rule = arrayfun (@(f2) qpp_rule (k, f1, f2), t.');
    tested = tested + k;
    found = found + sum (is_one);
    right = right + sum (is_one == rule);
  end
end
show ('coefficient pairs for k = 2 to 64, permutations, rule right', listed ([tested, found, right]), '89439 4254 89439');
show ('x + 6x^2 on 16 bits', truth (isequal (qpp (16, 1, 6), small_qpp)), 'True');
show ('31x + 64x^2, first places', listed (lte(1:6)), '0 95 318 669 124 731');
show ('permutation', truth (is_permutation (lte)), 'True');
show ('f(x + 8) - f(x)', listed (unique (mod (lte([9:K, 1:8]) - lte, K))), '248');
least = min (returning_sums (lte, 40));
show ('smallest a + b of a pair that returns twice, and the weight', listed ([least, 6 + 2 * least]), '32 70');
shifts = mod (64 * (0:7) .^ 2, K);
show ('the same as an ARP with Q = 8', truth (isequal (arp (K, 8, 31, shifts), lte)), 'True');
show ('its shifts', listed (shifts), '0 64 256 576 0 576 256 64');
place = places (lte);
at = [1, 4, 859, 868];
show ('a word with four ones, places in the second encoder and weight',
      sprintf ('%s, %d', listed (place(at + 1) + 1), weight (message (K, at), lte)), '32 893 902 29, 28');
moved = zeros (128, K);
for t = 0:127
  moved(t + 1, mod (at + 8 * t, K) + 1) = 1;
end
show ('of its 128 shifts by multiples of 8, weight 28', listed (sum (weight (moved, lte) == 28)), '126');
show ('QPP, complete up to 24, words found', listed (sum (spectrum(:, 1) == 3 & spectrum(:, 3) == 64)), '0');
stated = {'0 1 3 0 4 0 6 1 13 3 21 4 27 5 65 9 119 22 223 43 342', '7 1 17 3 46 7 104 12 199 32 306';
          '0 0 0 0 0 0 0 0 0 0 9 0 28 1 44 3 106 3 170 6 247', '9 0 17 1 31 3 80 3 152 5 214';
          '0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 500 3 2', '0 0 0 0 0 0 0 0 500 0 0'};
for i = 1:3
  part = spectrum(spectrum(:, 1) == i & spectrum(:, 3) == 4, 4:6);
  show (sprintf ('%s, at most four ones, words of weight 10 to 30', names{i + 1}),
        listed (arrayfun (@(w) sum (part(part(:, 2) == w, 3)), 10:30)), stated{i, 1});
  show (sprintf ('%s, the four-one words of weight 20 to 30', names{i + 1}),
        listed (arrayfun (@(w) sum (part(part(:, 2) == w & part(:, 1) == 4, 3)), 20:30)), stated{i, 2});
end
show ('QPP, ones, weight, number', rows_listed (part), '3 26 1, 4 28 500, 1 29 1, 2 29 2, 2 30 2');

head ('Almost regular permutations');
show ('k = 12, Q = 3, P = 5, shifts 0 3 9', listed (arp (12, 3, 5, [0, 3, 9])), '0 8 7 3 11 10 6 2 1 9 5 4');
show ('shifts 0 1 0', listed (arp (12, 3, 5, [0, 1, 0])), '0 6 10 3 9 1 6 0 4 9 3 7');
tested = 0;
found = 0;
right = 0;
for sizes = [8, 12, 16; 4, 3, 2]
  k = sizes(1);
  period = sizes(2);
  shifts = mod (floor ((0:k ^ period - 1).' ./ k .^ (0:period - 1)), k);
  for p = find (gcd (0:k - 1, k) == 1) - 1
    t = 0:k - 1;
    is_one = all (sort (mod (p * t + shifts(:, mod (t, period) + 1), k), 2) == t, 2);
    j = 0:period - 1;
    rule = all (sort (mod (p * j + shifts, period), 2) == j, 2);
    tested = tested + rows (shifts);
    found = found + sum (is_one);
    right = right + sum (is_one == rule);
  end
end
show ('cases, permutations, rule right', listed ([tested, found, right]), '25344 4096 25344');

head ('Parallel reads');
grids = {'QPP', small_qpp, {'0 4 8 12, 0 1 2 3', '7 11 15 3, 1 2 3 0', '10 14 2 6, 2 3 0 1', '9 13 1 5, 2 3 0 1'}, '0';
         'random', small_random, {'14 13 4 9, 3 3 1 2', '3 5 15 1, 0 1 3 0', '8 7 6 11, 2 1 1 2', '10 0 2 12, 2 0 0 3'}, '4'};
for n = 1:2
  for j = 0:3
    read = grids{n, 2}(j + 1 + 4 * (0:3));
    show (sprintf ('16 bits, %s, tick %d, bits and memories', grids{n, 1}, j),
          [listed(read), ', ', listed(floor (read / 4))], grids{n, 3}{j + 1});
  end
  show (sprintf ('16 bits, %s, ticks that collide', grids{n, 1}), listed (clashes (grids{n, 2}, 4)), grids{n, 4});
end
tested = 0;
right = 0;
for k = 2:64
  windows = find (mod (k, 1:k) == 0);
  for f1 = 0:k - 1
    for f2 = 0:k - 1
      if (qpp_rule (k, f1, f2))
        order = qpp (k, f1, f2);
        back = places (order);
        for w = windows
          tested = tested + 1;
          right = right + (clashes (order, w) == 0 && clashes (back, w) == 0);
        end
      end
    end
  end
end
show ('QPP and window lengths for k = 2 to 64, free of collisions in both directions', listed ([tested, right]), '23992 23992');
three = {random_order, '244 234 128 64'; spread_order, '258 231 127 64'; lte, '0 0 0 0'};
for i = 1:3
  show (sprintf ('%s, k = 1024, windows of 512, 256, 128 and 64, ticks that collide', names{i + 1}),
        listed (arrayfun (@(w) clashes (three{i, 1}, w), [512, 256, 128, 64])), three{i, 2});
end
show ('expected share without a collision for independent memories, M = 2, 4, 8',
      listed (arrayfun (@(m) factorial (m) / m ^ m, [2, 4, 8]), '%.4f'), '0.5000 0.0938 0.0024');

% Wrong blocks, wrong bits, blocks with two wrong bits, nearer and nearer within 30, then the block
% and the bit error rate, each with half the width of its interval and its estimate.
stated = {
  '2402 64915 231 188 164', '2.40e-01 8.37e-03 2.02e-02', '6.34e-03 3.32e-04 3.94e-05';
  '2903 19360 1206 1238 1182', '2.90e-02 1.04e-03 1.06e-02', '1.89e-04 1.14e-05 2.08e-05';
  '3223 9836 2278 2394 2363', '8.06e-03 2.77e-04 5.35e-03', '2.40e-05 1.14e-06 1.04e-05';
  '3189 7760 2618 2735 2724', '3.19e-03 1.11e-04 2.54e-03', '7.58e-06 3.26e-07 4.96e-06';
  '2178 60896 195 133 113', '2.18e-01 8.09e-03 1.71e-02', '5.95e-03 3.27e-04 4.03e-05';
  '2178 16450 806 818 754', '2.18e-02 9.05e-04 7.87e-03', '1.61e-04 1.09e-05 1.76e-05';
  '2108 6771 1389 1452 1413', '5.27e-03 2.24e-04 3.50e-03', '1.65e-05 9.50e-07 7.46e-06';
  '1808 4643 1482 1501 1494', '1.81e-03 8.33e-05 1.49e-03', '4.53e-06 2.80e-07 3.06e-06';
  '1587 53777 58 25 13', '1.59e-01 7.16e-03 3.04e-03', '5.25e-03 3.19e-04 1.06e-05';
  '651 8250 81 116 88', '6.51e-03 4.98e-04 9.62e-04', '8.06e-05 9.01e-06 3.36e-06';
  '237 1085 61 131 116', '5.93e-04 7.54e-05 2.72e-04', '2.65e-06 4.50e-07 9.50e-07';
  '98 398 27 68 60', '9.80e-05 1.94e-05 6.82e-05', '3.89e-07 9.27e-08 2.39e-07';
  '1640 56568 50 37 2', '1.64e-01 7.26e-03 1.23e-03', '5.52e-03 3.28e-04 4.78e-06';
  '702 9338 50 133 31', '7.02e-03 5.17e-04 3.26e-04', '9.12e-05 9.42e-06 1.27e-06';
  '196 1289 23 80 19', '4.90e-04 6.86e-05 7.39e-05', '3.15e-06 5.71e-07 2.87e-07';
  '51 291 5 27 9', '5.10e-05 1.40e-05 1.41e-05', '2.84e-07 8.42e-08 5.47e-08'};

head ('Measured and estimated floors');
show ('rate and tail loss in dB', sprintf ('%.5f %.4f', K / (3 * K + 8), 10 * log10 ((3 * K + 8) / (3 * K))), '0.33247 0.0113');
counts = records ('block');
for n = 1:rows (counts)
  row = counts(n, :);
  db = row(2) / 10;
  [block, bit] = estimates (row(1), db);
  v = measured (row);
  show (sprintf ('%s, %.1f dB, wrong blocks, wrong bits, with two, nearer, nearer within 30', names{row(1) + 1}, db),
        listed ([row(5), row(4), row(7:9)]), stated{n, 1});
  show ('  block rate, half interval, estimate', listed ([v(1:2), block], '%.2e'), stated{n, 2});
  show ('  bit rate, half interval, estimate', listed ([v(3:4), bit], '%.2e'), stated{n, 3});
end
show ('2 dB, wrong blocks that the estimates expect in a million', listed (1e6 * arrayfun (@(i) estimates (i, 2), 0:3)), '2540 1486 68 14');
show ('2 dB, one word of weight 10, 11, 20, 22 and 28', listed (word_error ([10, 11, 20, 22, 28], 2), '%.2e'),
      '5.85e-04 3.31e-04 2.21e-06 7.36e-07 2.78e-08');
shares = {1, [11, 12, 14], '0.223 0.380 0.165'; 2, [20, 22, 24, 26], '0.291 0.302 0.159 0.129'; 3, 28, '0.989'};
for n = 1:3
  part = light (shares{n, 1});
  each = part(:, 3) .* word_error (part(:, 2), 2);
  show (sprintf ('%s, 2 dB, share of the estimate from weight %s', names{shares{n, 1} + 1}, listed (shares{n, 2})),
        listed (arrayfun (@(w) sum (each(part(:, 2) == w)) / sum (each), shares{n, 2}), '%.3f'), shares{n, 3});
end

head ('Worked examples and exercises');
show ('pair at places 2 and 9 of 12 bits', listed ([pair_ones(7, 3), added(message (12, [1, 8]))]), '9 9');
show ('nine words of weight 20 at 2 dB', sprintf ('%.2e', 9 * word_error (20, 2)), '1.99e-05');
show ('argument of Q', sprintf ('%.3f', sqrt (40 * 1024 / 3080 * 10 ^ 0.2)), '4.591');
show ('k = 40, 3x + 10x^2', listed (qpp (40, 3, 10)(1:6)), '0 13 6 19 12 25');
show ('permutation', truth (is_permutation (qpp (40, 3, 10))), 'True');
show ('k = 40, 3x + 5x^2, permutation, f(0) to f(8)', [truth(is_permutation (qpp (40, 3, 5))), ' ', listed(qpp (40, 3, 5)(1:9))],
      'False 0 8 26 14 12 20 38 26 24');
show ('a single 1 in the last place of both orders, k = 8', listed (weight (message (8, 7), 0:7)), '9');
show ('lowest weight for S = 5 and S = 8', listed (6 + 2 * (1 + ceil (([5, 8] + 1) / 3))), '12 14');
show ('k = 6, 2x + 3x^2', listed (qpp (6, 2, 3)), '0 5 4 3 2 1');
rules = zeros (0, 2);
orders = zeros (0, 12);
for a = 0:11
  for b = 0:11
    if (qpp_rule (12, a, b))
      rules(end + 1, :) = [a, b];
      orders(end + 1, :) = qpp (12, a, b);
    end
  end
end
show ('k = 12, coefficient pairs', rows_listed (rules), '1 0, 1 6, 5 0, 5 6, 7 0, 7 6, 11 0, 11 6');
show ('k = 12, 5x + 6x^2 against 11x', truth (isequal (qpp (12, 5, 6), qpp (12, 11, 0))), 'True');
show ('k = 12, different orders among them', listed (rows (unique (orders, 'rows'))), '4');
step = 95;
found = 0;
for t = 1:4
  found(end + 1) = mod (found(end) + step, K);
  step = mod (step + 128, K);
end
show ('addresses by two additions', [listed(found), ' ', truth(isequal (found, lte(1:5)))], '0 95 318 669 124 True');
order = arp (12, 3, 5, [0, 3, 9]);
show ('ARP, k = 12, ticks that collide for windows of 1, 2, 3, 4 and 6',
      listed (arrayfun (@(w) clashes (order, w), [1, 2, 3, 4, 6])), '0 2 0 4 0');
read = order([1, 5, 9]);
show ('tick 0 with windows of 4, bits and memories', [listed(read), ', ', listed(floor (read / 4))], '0 11 1, 0 2 0');
show ('weight 20 against weight 28 at 2 dB', sprintf ('%.1f', word_error (20, 2) / word_error (28, 2)), '79.2');

printf ('All chapter 94 numbers reproduced.\n');
