% Reproduce the numbers in chapter 93 of Error Correction Coding, "Turbo Codes and Iterative Decoding".
%
%   octave --no-window-system --norc --quiet octave/ch93_turbo_codes_and_iterative_decoding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch93_turbo_codes_and_iterative_decoding.py and prints the same lines, which
% tools/compare-routes.sh checks. The simulated error rates are read from the records in data/ch93/.
%
% A code is a row of five coefficients, those of D and D^2 in the feedback and those of 1, D and D^2 in
% the parity. A state is twice the newer register bit plus the older one. Reliabilities are logarithms
% of P(0)/P(1), so a positive value favors the bit 0.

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
  s = strjoin (arrayfun (@(v) sprintf (form, v + 0), values, 'UniformOutput', false), ' ');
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

function c = chapter_code ()
  c = [1, 1, 1, 0, 1];          % feedback 1 + D + D^2, parity 1 + D^2
end

function [next, p] = step (state, bit, c)
  newer = floor (state / 2);
  older = mod (state, 2);
  w = mod (bit + c(1) * newer + c(2) * older, 2);
  next = 2 * w + newer;
  p = mod (c(3) * w + c(4) * newer + c(5) * older, 2);
end

function u = closing (state, c)
  u = mod (c(1) * floor (state / 2) + c(2) * mod (state, 2), 2);
end

function [parity, tail, states] = encode (bits, c)
  if (nargin < 2)
    c = chapter_code ();
  end
  k = numel (bits);
  states = zeros (1, k + 3);
  parity = zeros (1, k + 2);
  tail = zeros (1, 2);
  for t = 1:k + 2
    if (t <= k)
      u = bits(t);
    else
      u = closing (states(t), c);
      tail(t - k) = u;
    end
    [states(t + 1), parity(t)] = step (states(t), u, c);
  end
end

function v = hard (a, b)
  v = max (a, b);
end

function v = star (a, b)
  if (isinf (a) || isinf (b))
    v = max (a, b);
  else
    v = max (a, b) + log1p (exp (-abs (a - b)));
  end
end

function out = constituent (known, parity, join)
  % outputs for the message bits, with known = prior plus systematic value, then the two tail values
  c = chapter_code ();
  n = numel (known);
  k = n - 2;
  ahead = -Inf (n + 1, 4);
  ahead(1, 1) = 0;
  B = cell (1, n);
  G = cell (1, n);
  for t = 1:n
    rows = zeros (0, 4);
    for s = 0:3
      for u = 0:1
        if (t <= k || u == closing (s, c))
          [to, p] = step (s, u, c);
          rows(end + 1, :) = [s, to, p, u];
        end
      end
    end
    B{t} = rows;
    G{t} = ((1 - 2 * rows(:, 4)) * known(t) + (1 - 2 * rows(:, 3)) * parity(t)) / 2;
    for i = 1:rows_of (rows)
      to = rows(i, 2) + 1;
      ahead(t + 1, to) = join (ahead(t + 1, to), ahead(t, rows(i, 1) + 1) + G{t}(i));
    end
  end
  back = [0, -Inf, -Inf, -Inf];
  out = zeros (1, k);
  for t = n:-1:1
    row = -Inf (1, 4);
    top = -Inf (1, 2);
    rows = B{t};
    for i = 1:rows_of (rows)
      s = rows(i, 1) + 1;
      rest = G{t}(i) + back(rows(i, 2) + 1);
      row(s) = join (row(s), rest);
      top(rows(i, 4) + 1) = join (top(rows(i, 4) + 1), ahead(t, s) + rest);
    end
    if (t <= k)
      out(t) = top(1) - top(2);
    end
    back = row;
  end
end

function n = rows_of (M)
  n = size (M, 1);
end

function M = messages (k)
  M = double (dec2bin (0:2 ^ k - 1, k) - '0');
end

function out = split (M, totals, join)
  % the joined totals of the messages with a 0 in each place minus those with a 1
  k = columns (M);
  top = -Inf (k, 2);
  for i = 1:rows (M)
    for t = 1:k
      b = M(i, t) + 1;
      top(t, b) = join (top(t, b), totals(i));
    end
  end
  out = (top(:, 1) - top(:, 2))';
end

function out = direct (known, parity, join)
  M = messages (numel (known) - 2);
  totals = zeros (1, rows (M));
  for i = 1:rows (M)
    [own, tail] = encode (M(i, :));
    totals(i) = sum ((1 - 2 * [M(i, :), tail, own]) .* [known, parity]) / 2;
  end
  out = split (M, totals, join);
end

function H = loop (V, order, join, rounds, full)
  % every half iteration, with V the five received parts times 2 over the variance
  k = numel (V{1});
  prior = zeros (1, k);
  H = struct ('out1', {}, 'ext1', {}, 'given', {}, 'out2', {}, 'ext2', {}, 'prior', {}, 'final', {});
  for i = 1:rounds
    h.out1 = constituent ([prior + V{1}, V{2}], V{3}, join);
    h.ext1 = h.out1 - prior - V{1};
    if (full)
      h.given = h.out1(order);
    else
      h.given = h.ext1(order);
    end
    h.out2 = constituent ([h.given + V{1}(order), V{4}], V{5}, join);
    h.ext2 = h.out2 - h.given - V{1}(order);
    if (full)
      prior(order) = h.out2;
    else
      prior(order) = h.ext2;
    end
    final = zeros (1, k);
    final(order) = h.out2;
    h.prior = prior;
    h.final = final;
    H(i) = h;
  end
end

function [out, M, totals] = joint (V, order, join)
  M = messages (numel (V{1}));
  totals = zeros (1, rows (M));
  for i = 1:rows (M)
    bits = M(i, :);
    [p1, t1] = encode (bits);
    [p2, t2] = encode (bits(order));
    totals(i) = sum ((1 - 2 * [bits, t1, p1, t2, p2]) .* [V{:}]) / 2;
  end
  out = split (M, totals, join);
end

function found = returns (c, most)
  found = zeros (0, 2);
  for distance = 1:most
    state = 0;
    weight = 0;
    for t = 0:distance
      [state, p] = step (state, double (t == 0 || t == distance), c);
      weight += p;
    end
    if (state == 0)
      found(end + 1, :) = [distance, weight];
    end
  end
end

function q = tail_q (x)
  q = erfc (x / sqrt (2)) / 2;
end

function r = rate_of (k)
  r = k / (3 * k + 8);
end

function total = nearer (k, db)
  total = 0;
  for a = 1:min (59, floor ((k - 1) / 3))
    b = 1:min (60 - a, floor ((k - 1) / 3));
    total += sum ((k - 3 * a) * (k - 3 * b) .* tail_q (sqrt (2 * (6 + 2 * (a + b)) * rate_of (k) * 10 ^ (db / 10))));
  end
  total /= k * (k - 1) / 2;
end

function c = capacity (variance)
  parts = 2000;
  sigma = sqrt (variance);
  width = 24 * sigma / parts;
  y = 1 - 12 * sigma + (0:parts) * width;
  x = -2 * y / variance;
  loss = x;
  small = x <= 700;
  loss(small) = log1p (exp (x(small)));
  factor = 2 + 2 * mod (0:parts, 2);
  factor([1, end]) = 1;
  c = 1 - sum (factor .* loss / log (2) .* exp (-(y - 1) .^ 2 / (2 * variance))) * width / 3 / sqrt (2 * pi * variance);
end

function middle = limit (rate)
  low = -1.59;
  high = 10;
  for i = 1:40
    middle = (low + high) / 2;
    if (capacity (1 / (2 * rate * 10 ^ (middle / 10))) < rate)
      low = middle;
    else
      high = middle;
    end
  end
  middle = (low + high) / 2;
end

function A = records (name)
  folder = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch93');
  A = dlmread (fullfile (folder, [name, '.txt']), ' ', 1, 0);
end

function row = point (k, db, decoder, iteration)
  % messages, wrong bits, wrong blocks, sum of squares, blocks with two wrong bits, nearer blocks
  persistent A;
  if (isempty (A))
    A = records ('block');
  end
  row = A(A(:, 1) == k & A(:, 2) == db & A(:, 3) == decoder & A(:, 4) == iteration, 5:end);
end

function [rate, half] = bit_rate (k, db, decoder, iteration)
  row = point (k, db, decoder, iteration);
  n = row(1);
  spread = (row(4) - row(2) ^ 2 / n) / (n - 1);
  rate = row(2) / (n * k);
  half = 1.96 * sqrt (spread / n) / k;
end

function rates = rates_of (k, points, decoder, iteration, which)
  rates = zeros (1, numel (points));
  for i = 1:numel (points)
    if (which == 3)
      row = point (k, points(i), decoder, iteration);
      rates(i) = row(3) / row(1);
    else
      v = cell (1, 2);
      [v{:}] = bit_rate (k, points(i), decoder, iteration);
      rates(i) = v{which};
    end
  end
end

function V = example ()
  V = {2 * [-1, 1.5, 1.5, 1.5], 2 * [1.5, -1.5], 2 * [0.5, -1.5, -0.5, 1, -1, -1.5], ...
       2 * [1, 0.5], 2 * [-1.5, 1.5, -1, 1.5, 0.5, 0.5]};
end

function v = pattern (count, shift)
  i = 0:count - 1;
  v = (mod (7 * i .* i + 3 * i + shift, 11) - 5) / 2;
end

function gap = largest_gap (join)
  gap = 0;
  for shift = 0:19
    known = pattern (8, shift);
    parity = pattern (8, 3 * shift + 1);
    gap = max (gap, max (abs (constituent (known, parity, join) - direct (known, parity, join))));
  end
end

function encoding (message, order)
  head ('The example message');
  names = {'first', 'second'};
  inputs = {message, message(order)};
  stated = {'1011', '110011', '01', '00 10 11 11 11 01 00'; '1110', '101000', '00', '00 10 01 00 00 00 00'};
  for i = 1:2
    [parity, tail, states] = encode (inputs{i});
    show ([names{i}, ' encoder, input'], digits (inputs{i}), stated{i, 1});
    show ([names{i}, ' encoder, parity'], digits (parity), stated{i, 2});
    show ([names{i}, ' encoder, tail inputs'], digits (tail), stated{i, 3});
    show ([names{i}, ' encoder, states'], strjoin (cellstr (dec2bin (states, 2))', ' '), stated{i, 4});
  end
  show ('values sent and rate', sprintf ('%d %.2f', 3 * 4 + 8, rate_of (4)), '20 0.20');
  show ('Eb/N0 in dB at variance 1', sprintf ('%.2f', 10 * log10 (1 / (2 * rate_of (4)))), '3.98');
  show ('values kept with half of the parity', sprintf ('%d %.2f', 2 * 4 + 8, 4 / 16), '16 0.25');
end

function iteration (order)
  head ('One iteration on fixed values');
  V = example ();
  show ('systematic values', listed (V{1}), '-2 3 3 3');
  H = loop (V, order, @hard, 2, false);
  show ('decoder 1, output', listed (H(1).out1), '-2 2 2 2');
  show ('decoder 1, extrinsic', listed (H(1).ext1), '0 -1 -1 -1');
  show ('prior of decoder 2', listed (H(1).given), '-1 0 -1 -1');
  show ('decoder 2, output', listed (H(1).out2), '-3 -3 -3 5');
  show ('decoder 2, extrinsic', listed (H(1).ext2), '-5 -1 -5 3');
  show ('prior for iteration 2', listed (H(1).prior), '-1 3 -5 -5');
  show ('output in message order', listed (H(1).final), '-3 5 -3 -3');
  show ('second iteration, decoder 1', listed (H(2).out1), '-8 9 -8 -8');
  show ('second iteration, decoder 2', listed (H(2).final), '-17 13 -15 -11');
  [exact, M, totals] = joint (V, order, @hard);
  show ('all 16 messages, output', listed (exact), '-6 6 -6 -9');
  [best, place] = sort (totals, 'descend');
  s = arrayfun (@(i) sprintf ('%s:%.1f', digits (M(place(i), :)), best(i)), 1:3, 'UniformOutput', false);
  show ('best three messages', strjoin (s, ' '), '1011:14.5 0101:8.5 0010:5.5');
  sums = zeros (1, 16);
  for i = 1:16
    [own, tail] = encode (M(i, :));
    sums(i) = sum ((1 - 2 * [M(i, :), tail, own]) .* [V{1:3}]) / 2;
  end
  places = [1, 3];
  stated = {'0101:6.5 1000:8.5', '1000:8.5 1011:6.5'};
  for j = 1:2
    s = cell (1, 2);
    for b = 0:1
      those = sums;
      those(M(:, places(j)) != b) = -Inf;
      at = find (those == max (those), 1, 'last');
      s{b + 1} = sprintf ('%s:%.1f', digits (M(at, :)), those(at));
    end
    show (sprintf ('decoder 1, best sums for bit %d', places(j)), strjoin (s, ' '), stated{j});
  end
  S = loop (V, order, @star, 1, false);
  show ('log-MAP, decoder 1', listed (S.out1, '%.2f'), '-2.01 2.01 2.01 1.34');
  show ('log-MAP, decoder 2', listed (S.final, '%.2f'), '-3.62 5.42 -3.62 -3.45');
  F = loop (V, order, @hard, 10, true);
  show ('full output passed, prior of decoder 2', listed (F(1).given), '2 -2 2 2');
  show ('full output passed, output', listed (F(1).final), '1 5 1 1');
  show ('full output passed, signs after 10', digits (F(10).final < 0), '1000');
  show ('passes with max agree with the list', truth (largest_gap (@hard) < 1e-9), 'True');
  show ('passes with max* agree with the list', truth (largest_gap (@star) < 1e-9), 'True');
end

function distances ()
  head ('Two ones and the period');
  names = {'5/7', '7/5'};
  codes = [chapter_code(); 0, 1, 1, 1, 1];
  periods = [3, 2];
  stated = {'4 6 8 10', '3 4 5 6'};
  for i = 1:2
    found = returns (codes(i, :), 60);
    e = periods(i);
    show (sprintf ('%s, returns only at multiples of %d', names{i}, e), truth (isequal (found(:, 1)', e:e:60)), 'True');
    show (sprintf ('%s, first parity weights', names{i}), listed (found(1:4, 2)'), stated{i});
    show (sprintf ('%s, weight rule up to distance 60', names{i}), ...
          truth (all (found(:, 2) == found(:, 1) / e * (e - 1) + 2)), 'True');
  end
  [parity, tail] = encode ([1, 0, 0, 0, 0, 0, 0, 0]);
  show ('one 1 in eight bits, parity and tail', [digits(parity), ' ', digits(tail)], '1110110111 01');
  P = perms (1:8);
  total = 0;
  for i = 1:8
    for j = i + 3:3:8
      total += sum (mod (P(:, i) - P(:, j), 3) == 0);
    end
  end
  show ('pairs that return twice, all orders of 8', sprintf ('%d %.2f', total, total / 40320), '70560 1.75');
  formula = sum (sum ((8 - 3 * [1, 2])' * (8 - 3 * [1, 2]))) / nchoosek (8, 2);
  show ('the same from the formula', sprintf ('%.2f', formula), '1.75');
  show ('of these with both distances 3', sprintf ('%.3f', 5 * 5 / nchoosek (8, 2)), '0.893');
  [p1, t1] = encode ([0, 0, 0, 0, 0, 0, 1, 1]);
  [p2, t2] = encode ([0, 0, 0, 0, 0, 1, 1, 0]);
  show ('two ones at the end, ones of one encoder', sprintf ('%d %d', sum ([p1, t1]), sum ([p2, t2])), '3 4');
  k = [100, 1000, 10000];
  lightest = (k - 3) .^ 2 ./ (k .* (k - 1) / 2);
  show ('expected words of weight 10', listed (lightest, '%.3f'), '1.901 1.990 1.999');
  each = tail_q (sqrt (20 * k ./ (3 * k + 8) * 10 ^ 0.2));
  show ('their part of the bit error rate at 2 dB', listed (2 ./ k .* lightest .* each, '%.2e'), ...
        '2.54e-05 2.33e-06 2.31e-07');
  show ('chance that one of them is nearer at 2 dB', sprintf ('%.2e', each(2)), '5.85e-04');
  show ('expected nearer words, k = 1000 and 10000', listed ([nearer(1000, 2), nearer(10000, 2)], '%.2e'), ...
        '2.54e-03 2.52e-03');
  last = [10, 20];
  stated = {'2.73e-03 2.5e-03 3.0e-03', '2.72e-03 2.2e-03 3.2e-03'};
  for i = 1:2
    row = point (k(i + 1), 2, 0, last(i));
    share = row(5) / row(1);
    half = 1.96 * sqrt (row(5) * (1 - share)) / row(1);
    show (sprintf ('k = %d, share of blocks with two wrong bits', k(i + 1)), ...
          sprintf ('%.2e %.1e %.1e', share, share - half, share + half), stated{i});
  end
end

function limits ()
  head ('The limit for the rate');
  show ('rates 1/3 and 1/2', listed ([limit(1 / 3), limit(1 / 2)], '%.2f'), '-0.50 0.19');
  show ('k = 100, 1000, 10000, 65536', ...
        listed (arrayfun (@(k) limit (rate_of (k)), [100, 1000, 10000, 65536]), '%.2f'), '-0.53 -0.50 -0.50 -0.50');
  show ('rate 1000/2008', sprintf ('%.2f', limit (1000 / 2008)), '0.18');
end

function measured ()
  head ('The records');
  points = [0, 0.5, 1, 1.5, 2];
  last = [1, 2, 3, 5, 10];
  stated = {'1.3e-01 9.3e-02 6.0e-02 3.4e-02 1.7e-02', '9.2e-02 4.8e-02 1.6e-02 3.1e-03 3.9e-04', ...
            '7.8e-02 2.8e-02 4.1e-03 3.0e-04 2.6e-05', '6.5e-02 1.3e-02 6.6e-04 4.8e-05 1.2e-05', ...
            '5.7e-02 6.7e-03 2.1e-04 2.5e-05 8.2e-06'};
  for i = 1:5
    show (sprintf ('k = 1000, bit error rate, iteration %d', last(i)), ...
          listed (rates_of (1000, points, 0, last(i), 1), '%.1e'), stated{i});
  end
  show ('k = 1000, half-widths, iteration 10', listed (rates_of (1000, points, 0, 10, 2), '%.1e'), ...
        '1.4e-03 3.5e-04 2.0e-05 2.2e-06 7.5e-07');
  show ('k = 1000, block error rate, iteration 10', listed (rates_of (1000, points, 0, 10, 3), '%.1e'), ...
        '8.4e-01 2.4e-01 2.9e-02 8.6e-03 3.3e-03');
  names = {'max-log-MAP', 'factor 0.75', 'full output'};
  stated = {'1.4e-01 3.4e-02 9.6e-04 3.3e-05 8.7e-06', '1.6e-03 9.4e-04 7.1e-05 3.2e-06 8.2e-07'; ...
            '8.2e-02 1.1e-02 3.0e-04 2.8e-05 8.4e-06', '1.6e-03 4.9e-04 2.6e-05 2.0e-06 6.7e-07'; ...
            '1.3e-01 9.2e-02 4.9e-02 1.7e-02 3.1e-03', '7.7e-04 5.2e-04 2.3e-04 9.7e-05 2.7e-05'};
  for i = 1:3
    show ([names{i}, ', iteration 10'], listed (rates_of (1000, points, i, 10, 1), '%.1e'), stated{i, 1});
    show ([names{i}, ', half-widths'], listed (rates_of (1000, points, i, 10, 2), '%.1e'), stated{i, 2});
  end
  ratio = rates_of (1000, points, 1, 10, 1) ./ rates_of (1000, points, 0, 10, 1);
  show ('ratio max-log-MAP to log-MAP', listed (ratio, '%.2f'), '2.43 5.09 4.54 1.30 1.05');
  row = point (1000, 2, 0, 10);
  show ('2 dB: wrong blocks, two wrong bits, nearer', listed (row([3, 5, 6])), '669 546 588');
  row = point (1000, 1, 0, 10);
  show ('at 1 dB', listed (row([3, 5, 6])), '1156 483 477');
  A = records ('stop');
  average = zeros (1, 5);
  for i = 1:5
    s = A(A(:, 1) == 1000 & A(:, 2) == points(i), :);
    average(i) = s(4) / s(3);
  end
  show ('average iterations with the stopping rule', listed (average, '%.2f'), '9.62 6.95 4.29 3.20 2.60');
  s = A(A(:, 1) == 1000 & A(:, 2) == 1, :);
  show ('wrong blocks at 1 dB with and without it', listed ([s(5), row(3)]), '1304 1156');
  k = [100, 1000, 10000];
  last = [10, 10, 20];
  stated = {'1.14e-03 6.3e-05 2.02e-02', '8.22e-06 7.5e-07 3.34e-03', '5.67e-07 1.1e-07 2.78e-03'};
  rates = zeros (1, 3);
  for i = 1:3
    [rates(i), half] = bit_rate (k(i), 2, 0, last(i));
    show (sprintf ('k = %d at 2 dB', k(i)), ...
          sprintf ('%.2e %.1e %.2e', rates(i), half, rates_of (k(i), 2, 0, last(i), 3)), stated{i});
  end
  show ('bit error rate ratios', listed (rates(1:2) ./ rates(2:3)), '138 14');
  points = 0:5;
  stated = {'4.6e-02 2.4e-03 100 of 100', '6.0e-03 1.8e-03 75 of 100', '2.8e-06 2.0e-06 11 of 200', ...
            '2.2e-06 1.0e-06 40 of 1000', '1.2e-06 4.4e-07 34 of 1000', '1.4e-06 6.0e-07 35 of 1000'};
  for i = 1:6
    [rate, half] = bit_rate (65536, points(i) / 10, 0, 20);
    row = point (65536, points(i) / 10, 0, 20);
    show (sprintf ('k = 65536 at %.1f dB', points(i) / 10), ...
          sprintf ('%.1e %.1e %d of %d', rate, half, row(3), row(1)), stated{i});
  end
  show ('distance to the limit at 0.3 dB', sprintf ('%.2f', 0.3 - limit (rate_of (65536))), '0.80');
  show ('k = 1000, distance to the limit at 2 dB', sprintf ('%.1f', 2 - limit (rate_of (1000))), '2.5');
  row = point (65536, 0.1, 0, 20);
  show ('wrong bits in a wrong block at 0.1 dB', sprintf ('%.0f', row(2) / row(3)), '522');
  A = records ('small');
  stated = {'93760 13421 9016 19102 13654 12265', '98029 2372 1047 3528 2099 1998'};
  for i = 1:2
    show (sprintf ('k = 8 at %.0f dB', A(i, 2)), listed (A(i, [4, 6:10])), stated{i});
  end
end

function examples (order)
  head ('Worked examples and exercises');
  message = [0, 1, 0, 0, 1, 0, 0, 0];
  orders = [4, 2, 7, 1, 5, 8, 3, 6; 2, 7, 5, 1, 8, 3, 6, 4];
  stated = {'0111100000 00, 0111100000 00, weight 10', '0111100000 00, 1101011001 11, weight 14'};
  for i = 1:2
    [p1, t1] = encode (message);
    [p2, t2] = encode (message(orders(i, :)));
    show (['order ', digits(orders(i, :))], ...
          sprintf ('%s %s, %s %s, weight %d', digits (p1), digits (t1), digits (p2), digits (t2), ...
                   2 + sum ([p1, t1, p2, t2])), stated{i});
  end
  show ('variance at 1 dB, k = 1000', sprintf ('%.3f', 1 / (2 * rate_of (1000) * 10 ^ 0.1)), '1.195');
  show ('distance to the limit at 1 dB, k = 1000', sprintf ('%.2f', 1 - limit (rate_of (1000))), '1.50');
  bits = [0, 1, 1, 0];
  [p1, t1] = encode (bits);
  [p2, t2] = encode (bits(order));
  show ('message 0110', sprintf ('%s %s, %s %s', digits (p1), digits (t1), digits (p2), digits (t2)), ...
        '010001 11, 111100 00');
  show ('expected words of weight 10, k = 40', sprintf ('%.3f', 37 * 37 / nchoosek (40, 2)), '1.755');
  show ('k = 40, cost of the tails in dB', sprintf ('%.2f', 10 * log10 (128 / 120)), '0.28');
  show ('k = 1000, cost of the tails in dB', sprintf ('%.3f', 10 * log10 (3008 / 3000)), '0.012');
end

order = [3, 1, 4, 2];           % position read by the second encoder at each tick
encoding ([1, 0, 1, 1], order);
iteration (order);
distances ();
limits ();
measured ();
examples (order);
printf ('All chapter 93 numbers reproduced.\n');
