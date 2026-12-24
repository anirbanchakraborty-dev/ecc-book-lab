% Recompute the numbers of chapter 80 of Error Correction Coding, "Lab:
% Soft-Decision Gain".
%
%     octave --no-gui --quiet octave/ch80_lab_soft_decision_gain.m
%
% The twin of python/ch80_lab_soft_decision_gain.py. It prints the same lines and
% stops with exit code 1 at the first number that differs from the text. The
% simulated counts and the counted operations are read from data/ch80/.

1;

function show (label, value, stated)
  if strcmp (value, stated)
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function s = words (values, form)
  if nargin < 2
    form = '%d';
  end
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function [n, k, t] = shape (name)
  if strcmp (name, 'small')
    n = 8; k = 4; t = 1;
  else
    n = 32; k = 21; t = 2;
  end
end

function y = ratio (decibels)
  y = 10 ^ (decibels / 10);
end

function y = tail (x)
  y = 0.5 * erfc (x / sqrt (2));
end

function p = flip_rate (n, k, decibels)
  p = tail (sqrt (2 * k / n * ratio (decibels)));
end

function total = bounded (name, decibels)
  [n, k, t] = shape (name);
  p = flip_rate (n, k, decibels);
  total = 0;
  for i = t+1:n
    total = total + nchoosek (n, i) * p ^ i * (1 - p) ^ (n - i);
  end
end

function y = uncoded (k, decibels)
  y = -expm1 (k * log1p (-tail (sqrt (2 * ratio (decibels)))));
end

function x = solve (f, target)
  low = -5; high = 40;
  for i = 1:100
    middle = (low + high) / 2;
    if f (middle) > target
      low = middle;
    else
      high = middle;
    end
  end
  x = (low + high) / 2;
end

function [lo, hi] = wilson (k, n)
  z = 1.96; p = k / n;
  centre = (p + z * z / (2 * n)) / (1 + z * z / n);
  half = z * sqrt (p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n);
  lo = centre - half; hi = centre + half;
end

function y = crossing (xs, rates, target)
  y = NaN;
  for i = 1:numel (xs)-1
    if rates(i) >= target && target >= rates(i+1)
      y = xs(i) + (xs(i+1) - xs(i)) * log (rates(i) / target) / log (rates(i) / rates(i+1));
      return
    end
  end
end

function h = paired_half (more, fewer, n)
  h = 1.96 * sqrt (more + fewer - (more - fewer) ^ 2 / n) / n;
end

function out = weights (columns, m)
  n = numel (columns);
  dual = zeros (1, n + 1);
  for c = 0:2^m-1
    w = 0;
    for i = 1:n
      w = w + mod (sum (bitget (bitand (columns(i), c), 1:m)), 2);
    end
    dual(w+1) = dual(w+1) + 1;
  end
  out = zeros (1, n + 1);
  for j = 0:n
    total = 0;
    for i = find (dual) - 1
      inner = 0;
      for a = max (0, j - n + i):min (i, j)
        inner = inner + (-1) ^ a * nchoosek (i, a) * nchoosek (n - i, j - a);
      end
      total = total + dual(i+1) * inner;
    end
    out(j+1) = total / 2 ^ m;
  end
end

function columns = bch_columns ()
  power = 1;
  for i = 1:30
    v = 2 * power(end);
    if v >= 32
      v = bitxor (v, 37);
    end
    power(end+1) = v;
  end
  columns = zeros (1, 32);
  for i = 0:30
    e = 30 - i;
    columns(i+1) = 1024 + 32 * power(e+1) + power(mod (3 * e, 31) + 1);
  end
  columns(32) = 1024;
end

function total = union_bound (name, spectrum, decibels)
  [n, k] = shape (name);
  total = 0;
  for w = 1:n
    if spectrum(w+1) > 0
      total = total + spectrum(w+1) * tail (sqrt (2 * w * k / n * ratio (decibels)));
    end
  end
end

function [names, m] = record (file)
  folder = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch80');
  lines = strsplit (strtrim (fileread (fullfile (folder, file))), "\n");
  names = strsplit (lines{1}, ' ');
  names = names(2:end);
  m = cell2mat (cellfun (@(s) sscanf (s, '%f').', lines(2:end).', 'UniformOutput', false));
end

function s = named (file)
  folder = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch80');
  s = struct ();
  for line = strsplit (strtrim (fileread (fullfile (folder, file))), "\n")
    part = strsplit (line{1}, ' ');
    s.(part{1}) = str2double (part{2});
  end
end

function d = load_code (name)
  [names, m] = record ([name '_wrong.txt']);
  d.x = m(:, 1).';
  d.n = m(1, 2);
  d.order = names(3:end);
  for i = 3:numel (names)
    d.wrong.(names{i}) = m(:, i).';
  end
  [columns, near] = record ([name '_closer.txt']);
  for i = 3:numel (columns)
    d.closer.(columns{i}) = near(:, i).';
  end
  [~, d.pairs] = record ([name '_pairs.txt']);
end

function c = pair (d, x, a, b)
  i = find (strcmp (d.order, a)) - 1;
  j = find (strcmp (d.order, b));
  c = d.pairs(d.pairs(:, 1) == x & d.pairs(:, 2) == i, 2 + j);
end

function out = simulated_crossing (d, name, target)
  counts = d.wrong.(name);
  [lo, hi] = arrayfun (@(c) wilson (c, d.n), counts);
  out = [crossing(d.x, counts / d.n, target), crossing(d.x, lo, target), crossing(d.x, hi, target)];
end

function out = loss (d, a, b, target)
  one = simulated_crossing (d, a, target);
  two = simulated_crossing (d, b, target);
  out = [one(1) - two(1), hypot((one(3) - one(2)) / 2, (two(3) - two(2)) / 2)];
end

function e = small_table (bits, labels)
  % Flipped position, 0 for no error, or -1 when the hard decoder gives up.
  label = 0;
  for x = labels(bits == 1)
    label = bitxor (label, x);
  end
  if mod (sum (bits), 2)
    e = find (labels == label);
  elseif label == 0
    e = 0;
  else
    e = -1;
  end
end

function [best, word] = small_chase (z, r, p, labels)
  [~, order] = sort (r);
  best = Inf; word = z;
  for m = 0:2^p-1
    g = bitxor (m, floor (m / 2));
    trial = z;
    for j = 1:p
      if bitget (g, j)
        trial(order(j)) = 1 - trial(order(j));
      end
    end
    e = small_table (trial, labels);
    if e == -1
      continue
    end
    if e > 0
      trial(e) = 1 - trial(e);
    end
    d = sum (r(trial != z));
    if d < best
      best = d; word = trial;
    end
  end
end

function book = small_codewords (labels)
  book = [];
  for v = 0:255
    bits = bitget (v, 8:-1:1);
    if small_table (bits, labels) == 0
      book(end+1, :) = bits;
    end
  end
end

function example (labels)
  sent = [1 1 0 0 0 1 0 1];
  received = [-6 1 -2 9 5 -7 8 3];
  z = double (received < 0);
  r = abs (received);
  show ('hard decisions', words (z), '1 0 1 0 0 1 0 0');
  [hard, word] = small_chase (z, r, 0, labels);
  show ('hard decoder', words (word), '1 0 1 0 0 1 1 0');
  show ('positions the hard answer changes and the sent word changes', ...
        words ([sum(word != z), sum(sent != z)]), '1 3');
  show ('discrepancies of the hard answer and the sent word', words ([hard, sum(r(sent != z))]), '8 6');
  [one, ~] = small_chase (z, r, 1, labels);
  [two, word] = small_chase (z, r, 2, labels);
  show ('Chase discrepancies for one and two tested positions', words ([one, two]), '8 6');
  show ('Chase with two positions finds the sent word', words (all (word == sent)), '1');
  book = small_codewords (labels);
  basis = [];
  [~, order] = sort (-r);
  for q = order
    trial = [basis q];
    if rows (unique (book(:, trial), 'rows')) == 2 ^ numel (trial)
      basis = trial;
    end
  end
  show ('labels of the most reliable basis', words (labels(basis)), '3 1 2 5');
  again = book(all (book(:, basis) == z(basis), 2), :);
  show ('codewords that agree with the basis, and whether that one was sent', ...
        words ([rows(again), all(again(1, :) == sent)]), '1 1');
  all_d = sort (sum ((book != z) .* r, 2));
  show ('three least discrepancies of the 16 codewords', words (all_d(1:3)), '6 8 13');
end

function order_one (labels)
  book = small_codewords (labels);
  sets = 0; good = 0;
  for basis = nchoosek (1:8, 4).'
    b = basis.';
    if rows (unique (book(:, b), 'rows')) < 16
      continue
    end
    sets = sets + 1;
    outside = setdiff (1:8, b);
    missing = zeros (1, 4); fine = true;
    unit = eye (4);
    for a = 1:4
      row = book(all (book(:, b) == unit(a, :), 2), outside);
      hole = find (row == 0);
      fine = fine && numel (hole) == 1;
      missing(a) = hole(1);
    end
    good = good + (fine && numel (unique (missing)) == 4);
  end
  show ('information sets of the (8,4) code, and those with the pattern of the proof', ...
        words ([sets, good]), '56 56');
end

function gain_lines (d, name, target, rows_)
  exact = solve (@(x) bounded (name, x), target);
  for i = 1:2:numel (rows_)
    c = simulated_crossing (d, rows_{i}, target);
    show (sprintf ('%s, gain of %s at %g, dB and interval', name, rows_{i}, target), ...
          words (exact - c([1 3 2]), '%.2f'), rows_{i+1});
  end
end

function order_zero (labels)
  book = small_codewords (labels);
  y = ones (1, 8);
  y(labels == 3) = -0.5;
  y(ismember (labels, [2 1 0])) = 0.4;
  z = double (y < 0);
  r = abs (y);
  kept = [];
  [~, by] = sort (-r);
  for i = by
    if rows (unique (book(:, [kept i]), 'rows')) == 2 * 2 ^ numel (kept)
      kept = [kept i];
    end
  end
  answer = book(all (book(:, kept) == z(kept), 2), :);
  show ('order 0 on the counterexample, labels of the ones', words (sort (labels(answer(1, :) == 1))), '0 1 2 3');
  show ('its discrepancy, that of the sent word, squared length of the noise', ...
        words ([sum((answer(1, :) != z) .* r), sum(z .* r), sum((y - 1) .^ 2)], '%.2f'), '1.20 0.50 3.33');
  d = load_code ('small');
  few = d.wrong.osd0 ./ d.wrong.ml;
  show ('errors of order 0 against maximum likelihood at 2 and 6.5 dB', words (few([1 end]), '%.2f'), '1.44 3.96');
  hard = d.wrong.hard(d.x == 6);
  ml = d.wrong.ml(d.x == 6);
  show ('(8,4) at 6 dB, hard decisions against maximum likelihood, 95% half-width', ...
        words ([hard / ml, 1.96 * hard / ml * sqrt(1 / hard + 1 / ml)], '%.0f'), '32 3');
  p = flip_rate (8, 4, 6);
  show ('(8,4) at 6 dB, no wrong decision and one', words ([(1 - p) ^ 8, 8 * p * (1 - p) ^ 7], '%.5f'), '0.83010 0.15638');
  show ('order 1, the two logarithms', words ([log(0.011194 / 0.01), log(0.011194 / 0.003925)], '%.5f'), '0.11279 1.04801');
  p = flip_rate (3, 1, 4);
  show ('majority of three copies at 4 dB', sprintf ('%.5f', 3 * p ^ 2 - 2 * p ^ 3), '0.02684');
  show ('limiting gain of 3 copies in dB', sprintf ('%.2f', 10 * log10 (6 / 4)), '1.76');
end

function main ()
  labels = [5 7 6 3 4 2 1 0];
  example (labels);
  order_one (labels);

  small = weights (8 + labels, 4);
  large = weights (bch_columns (), 11);
  show ('weights of the (8,4) code', words (find (small) - 1), '0 4 8');
  show ('codewords of the (8,4) code by weight', words (small(small > 0)), '1 14 1');
  show ('codewords of the (32,21) code of weights 6 and 8', words (large([7 9])), '992 10540');
  show ('codewords of the (32,21) code', words (sum (large)), '2097152');

  show ('bit error rates at 4 dB', words ([flip_rate(8, 4, 4), flip_rate(32, 21, 4)], '%.5f'), '0.05650 0.03471');
  show ('exact hard-decision word error rates at 4 dB', ...
        words ([bounded('small', 4), bounded('large', 4)], '%.5f'), '0.07119 0.09848');

  s = load_code ('small');
  l = load_code ('large');
  n = s.n;
  show ('words at each point, points', words ([n, numel(s.x), numel(l.x)]), '1000000 10 8');
  worst = 0;
  sets = {'small', s; 'large', l};
  for i = 1:2
    for j = 1:numel (sets{i, 2}.x)
      e = bounded (sets{i, 1}, sets{i, 2}.x(j));
      worst = max (worst, abs (sets{i, 2}.wrong.hard(j) - n * e) / sqrt (n * e * (1 - e)));
    end
  end
  show ('largest distance from the exact formula in standard errors', sprintf ('%.2f', worst), '1.73');

  old = named ('chapter79.txt');
  show ('chapter 79 repeated with its seed', words ([old.hard, old.chase3, old.bits5]), '19664 1974 2123');
  four = find (l.x == 4);
  show ('the same decoders on new noise at 4 dB', ...
        words ([l.wrong.hard(four), l.wrong.chase3(four), l.wrong.bits5(four)]), '98438 9998 10613');

  show ('(8,4) hard', words (s.wrong.hard), '199456 160884 126651 96305 71551 50456 34156 22121 13690 7720');
  show ('(8,4) Chase p=1', words (s.wrong.chase1), '88341 64646 45695 30672 19797 12028 6737 3605 1775 799');
  show ('(8,4) Chase p=2', words (s.wrong.chase2), '59236 40708 26863 16685 9874 5344 2678 1255 508 207');
  show ('(8,4) order 0', words (s.wrong.osd0), '78492 57031 39919 26826 17147 10237 5793 3099 1556 681');
  show ('(8,4) maximum likelihood', words (s.wrong.ml), '54524 37222 24284 14738 8743 4631 2254 1075 429 172');
  differ = 0;
  for x = s.x
    differ = differ + pair (s, x, 'osd1', 'ml') + pair (s, x, 'ml', 'osd1');
  end
  show ('(8,4) words on which order 1 and maximum likelihood differ', words (differ), '0');
  lines = {'hard', '431793 330360 237561 159829 98438 55773 28484 13135', ...
           'chase2', '224708 145460 84883 44994 20796 8340 2936 848', ...
           'chase3', '162914 97602 51870 24789 9998 3418 1046 241', ...
           'chase6', '102512 55378 26286 11121 3865 1196 300 64', ...
           'osd0', '220505 149743 94772 55873 30425 14973 6936 2834', ...
           'osd1', '102491 55467 26387 11194 3925 1221 314 65', ...
           'osd2', '100015 53781 25417 10753 3731 1153 297 59'};
  for i = 1:2:numel (lines)
    show (['(32,21) ' lines{i}], words (l.wrong.(lines{i})), lines{i+1});
  end
  show ('(32,21) bound on maximum likelihood', words (l.closer.any), '100011 53778 25416 10753 3731 1153 297 59');
  [lo, hi] = wilson (l.wrong.chase3(four), n);
  show ('Chase p=3 at 4 dB, rate and interval', words ([l.wrong.chase3(four) / n, lo, hi], '%.5f'), ...
        '0.01000 0.00980 0.01019');

  show ('4 dB, p=3 wrong and p=6 right, then the reverse', ...
        words ([pair(l, 4, 'chase3', 'chase6'), pair(l, 4, 'chase6', 'chase3')]), '6539 406');
  show ('4 dB, order 1 wrong and order 2 right, then the reverse', ...
        words ([pair(l, 4, 'osd1', 'osd2'), pair(l, 4, 'osd2', 'osd1')]), '268 74');
  a = pair (l, 4, 'osd1', 'chase6');
  b = pair (l, 4, 'chase6', 'osd1');
  show ('4 dB, order 1 wrong and p=6 right, then the reverse', words ([a, b]), '309 249');
  show ('paired difference in millionths, and its half-width', ...
        words ([(a - b) / n * 1e6, paired_half(a, b, n) * 1e6], '%.1f'), '60.0 46.3');
  both = (l.wrong.osd1(four) + l.wrong.chase6(four)) / n;
  show ('half-width from two independent runs, in millionths', sprintf ('%.0f', 1.96 * sqrt (both / n) * 1e6), '173');

  cases = {'small', 4, 1e-2, '6.281 5.951'; 'small', 4, 1e-3, '7.991 7.823'; ...
           'large', 21, 1e-2, '5.660 7.368'; 'large', 21, 1e-3, '6.794 8.816'};
  for i = 1:4
    [name, k, target, stated] = cases{i, :};
    show (sprintf ('%s, dB for hard decisions and for uncoded words at %g', name, target), ...
          words ([solve(@(x) bounded (name, x), target), solve(@(x) uncoded (k, x), target)], '%.3f'), stated);
  end
  gain_lines (s, 'small', 1e-2, {'chase1', '1.62 1.60 1.64', 'chase2', '2.29 2.28 2.31', ...
              'chase3', '2.41 2.39 2.43', 'osd0', '1.76 1.74 1.78', 'ml', '2.41 2.39 2.43'});
  gain_lines (s, 'small', 1e-3, {'chase1', '1.63 1.59 1.67', 'chase2', '2.37 2.33 2.40', ...
              'chase3', '2.45 2.42 2.48', 'osd0', '1.72 1.68 1.76', 'ml', '2.45 2.42 2.48'});
  gain_lines (l, 'large', 1e-2, {'chase1', '0.71 0.70 0.72', 'chase2', '1.26 1.25 1.27', ...
              'chase3', '1.66 1.65 1.67', 'chase4', '1.93 1.92 1.94', 'chase5', '2.06 2.05 2.07', ...
              'chase6', '2.11 2.10 2.12', 'osd0', '0.90 0.88 0.91', 'osd1', '2.11 2.10 2.12', ...
              'osd2', '2.13 2.12 2.13'});
  gain_lines (l, 'large', 1e-3, {'chase2', '1.36 1.33 1.38', 'chase3', '1.78 1.76 1.80', ...
              'chase4', '2.07 2.05 2.09', 'chase5', '2.19 2.17 2.22', 'chase6', '2.23 2.20 2.25', ...
              'osd1', '2.22 2.20 2.24', 'osd2', '2.24 2.22 2.26'});
  worst = 0;
  spectra = {small, large};
  for i = 1:2
    name = sets{i, 1}; xs = sets{i, 2}.x;
    for f = {@(x) bounded(name, x), @(x) union_bound(name, spectra{i}, x)}
      for target = [1e-2 1e-3]
        got = crossing (xs, arrayfun (f{1}, xs), target);
        if ! isnan (got)
          worst = max (worst, abs (got - solve (f{1}, target)));
        end
      end
    end
  end
  show ('largest reading error on a half-decibel grid, dB', sprintf ('%.3f', worst), '0.007');
  show ('dB from order 1 to order 2 at 0.01, and half-width', words (loss (l, 'osd1', 'osd2', 1e-2), '%.2f'), '0.02 0.01');

  ops = named ('work.txt');
  row = ops.hard;
  for p = 1:6
    row(end+1) = ops.(sprintf ('chase%d', p));
  end
  show ('operations per word, hard and p=1 to 6', words (row / ops.words, '%.0f'), '34 70 110 157 221 319 489');
  show ('operations per word, orders 0 to 2', words ([ops.osd0, ops.osd1, ops.osd2] / ops.words, '%.0f'), '321 486 2295');

  w = l.wrong;
  show ('few bits at 4 dB, 5 4 3 2 bits and sign with one bit', ...
        words ([w.bits5(four), w.bits4(four), w.bits3(four), w.bits2(four), w.sign2(four)]), ...
        '10613 12749 24031 217119 30375');
  show ('few bits at 5.5 dB, 2 bits and hard decisions', words ([w.bits2(end), w.hard(end)]), '85919 13135');
  few = {'bits5', '0.03 0.01', 'bits4', '0.12 0.01', 'bits3', '0.55 0.01', 'sign2', '0.70 0.02'};
  for i = 1:2:numel (few)
    show (sprintf ('dB lost by %s at 0.01, and half-width', few{i}), ...
          words (loss (l, few{i}, 'chase3', 1e-2), '%.2f'), few{i+1});
  end
  sigma = sqrt (1 / (2 * 21 / 32 * ratio (4)));
  zero = tail (0.5 / sigma) - tail (1.5 / sigma);
  show ('share of zeros with two bits at 4 dB, and zeros in a word', words ([zero, 32 * zero], '%.3f'), '0.179 5.720');

  d = [3 5 7];
  show ('limiting gains for d of 3, 5, 7 and any even d, dB', ...
        words ([10 * log10(2 * d ./ (d + 1)), 10 * log10(2)], '%.2f'), '1.76 2.22 2.43 3.01');
  stated = {'2.41 2.61 2.71 2.80 2.92', '2.14 2.44 2.55 2.67 2.86'};
  for i = 1:2
    name = sets{i, 1}; out = [];
    for e = [3 6 9 15 50]
      out(end+1) = solve (@(x) bounded (name, x), 10 ^ -e) ...
                   - solve (@(x) union_bound (name, spectra{i}, x), 10 ^ -e);
    end
    show ([name ', guaranteed gain at 1e-3, 1e-6, 1e-9, 1e-15 and 1e-50'], words (out, '%.2f'), stated{i});
  end
  show ('ten times the logarithm of pi over 2', sprintf ('%.2f', 10 * log10 (pi / 2)), '1.96');
  lost = [];
  for copies = [3 11 101 1001]
    p = tail (sqrt (2 * ratio (4) / copies));
    i = (floor (copies / 2) + 1):copies;
    fail = sum (exp (gammaln (copies + 1) - gammaln (i + 1) - gammaln (copies - i + 1) ...
                     + i * log (p) + (copies - i) * log1p (-p)));
    lost(end+1) = 4 - solve (@(x) tail (sqrt (2 * ratio (x))), fail);
  end
  show ('repetition code at 4 dB, dB lost by majority voting, 3 11 101 1001 copies', ...
        words (lost, '%.2f'), '1.30 1.79 1.94 1.96');

  show ('(8,4) at 6 dB, bit error rate and exact word error rate', ...
        words ([flip_rate(8, 4, 6), bounded('small', 6)], '%.5f'), '0.02301 0.01351');
  at = find (l.x == 3.5);
  step = log (w.osd1(at) / 1e4) / log (w.osd1(at) / w.osd1(four));
  show ('order 1, share of the half decibel and crossing', words ([step, 3.5 + step / 2], '%.4f'), '0.1076 3.5538');
  values = [0.93 -0.31 1.62 -0.09];
  few = {5, '7 -2 13 -1'; 4, '4 -1 6 0'; 3, '2 -1 3 0'; 2, '1 0 1 0'};
  for i = 1:4
    bits = few{i, 1};
    m = min (floor (abs (values) * 2 ^ (bits - 2) + 0.5), 2 ^ (bits - 1) - 1);
    m(values < 0) = 0 - m(values < 0);
    show (sprintf ('four values in %d bits', bits), words (m), few{i, 2});
  end
  plain = solve (@(x) uncoded (4, x), 1e-3);
  soft = simulated_crossing (s, 'ml', 1e-3);
  show ('exercise, coding gain of hard and ML decoding of the (8,4) code at 0.001', ...
        words ([plain - solve(@(x) bounded ('small', x), 1e-3), plain - soft(1)], '%.2f'), '-0.17 2.28');
  a = pair (l, 5, 'chase3', 'osd1');
  b = pair (l, 5, 'osd1', 'chase3');
  show ('exercise, 5 dB, p=3 against order 1', words ([a, b]), '784 52');
  show ('exercise, difference and half-width in millionths', ...
        words ([a - b, paired_half(a, b, n) * 1e6], '%.0f'), '732 57');
  order_zero (labels);
  printf ('All chapter 80 numbers reproduced.\n');
end

main ();
