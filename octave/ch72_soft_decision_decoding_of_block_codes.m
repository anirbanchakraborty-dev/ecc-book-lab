% Reproduce the numbers in chapter 72 of Error Correction Coding,
% "Soft-Decision Decoding of Block Codes", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch72_soft_decision_decoding_of_block_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch72_soft_decision_decoding_of_block_codes.py and prints the
% same lines, which tools/compare-routes.sh checks. The simulated counts are read from
% data/ch72/simulation.txt, as in the Python script.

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

function s = bits (w)
  s = sprintf ('%d', w);
end

function s = list (fmt, v)
  s = strtrim (sprintf ([fmt, ' '], v));
end

function z = hard (y)
  z = double (y < 0);
end

function v = disc (c, z, rel)
  % the reliabilities added over the positions where c differs from z
  v = sum (rel(c != z));
end

function w = binary (n)
  % all words of n bits, one to a row, in counting order
  w = zeros (2 ^ n, n);
  for i = 1:n
    w(:, i) = mod (floor ((0:2 ^ n - 1)' / 2 ^ (n - i)), 2);
  end
end

function s = syndrome (w)
  s = 0;
  for i = find (w)
    s = bitxor (s, i);
  end
end

function w = correct (w)
  s = syndrome (w);
  if (s > 0)
    w(s) = 1 - w(s);
  end
end

function w = flip (w, positions)
  w(positions) = 1 - w(positions);
end

function v = q_function (x)
  v = 0.5 * erfc (x / sqrt (2));
end

function [lo, hi] = wilson (k, n)
  z = 1.96;
  p = k / n;
  mid = p + z * z / (2 * n);
  half = z * sqrt (p * (1 - p) / n + z * z / (4 * n * n));
  lo = (mid - half) / (1 + z * z / n);
  hi = (mid + half) / (1 + z * z / n);
end

function code = hamming_words ()
  w = binary (7);
  keep = false (128, 1);
  for i = 1:128
    keep(i) = syndrome (w(i, :)) == 0;
  end
  code = w(keep, :);
end

function s = numbers (n, k, d)
  p = floor (d / 2);
  v = [2 ^ k, floor((d + 1) / 2), nchoosek(n, p), 2 ^ p, p + 1, 1 + k, 1 + k + nchoosek(k, 2), 2 ^ (n - k)];
  s = list ('%d', v);
end

function main ()
  code7 = hamming_words ();

  head ('Four bits with a parity bit');
  y = [0.9, -0.1, 1.1, 0.8];
  z = hard (y);
  rel = abs (y);
  show ('hard decision', bits (z), '0100');
  w = binary (4);
  even = w(mod (sum (w, 2), 2) == 0, :);
  d = zeros (1, 8);
  for i = 1:8
    d(i) = disc (even(i, :), z, rel);
  end
  [ds, order] = sort (d);
  ranked = even(order, :);
  show ('least discrepancy', sprintf ('%s %.1f', bits (ranked(1, :)), ds(1)), '0000 0.1');
  s = '';
  for i = 2:4
    s = [s, sprintf('%s:%.1f ', bits (ranked(i, :)), ds(i))];
  end
  show ('the other single flips', strtrim (s), '0101:0.8 1100:0.9 0110:1.1');
  corr = ((-1) .^ ranked(1:4, :)) * y';
  show ('correlations', list ('%.1f', corr), '2.7 1.3 1.1 0.7');
  show ('sum of the reliabilities', sprintf ('%.1f', sum (rel)), '2.9');
  show ('sum less twice the discrepancy', list ('%.1f', sum (rel) - 2 * ds(1:4)), '2.7 1.3 1.1 0.7');
  factor = 2 / 0.8 ^ 2;
  show ('LLRs at sigma 0.8', list ('%.4f', factor * y), '2.8125 -0.3125 3.4375 2.5000');
  show ('chance that bit 2 is wrong', sprintf ('%.3f', 1 / (1 + exp (factor * 0.1))), '0.423');
  weight = exp (-factor * ds);
  show ('posterior of the two best words', list ('%.3f', weight(1:2) / sum (weight)), '0.801 0.090');

  head ('Wagner decoding with a zero reliability');
  y = [0.0, -0.7, 0.4, 0.0, 0.5];
  z = hard (y);
  rel = abs (y);
  w = binary (5);
  even = w(mod (sum (w, 2), 2) == 0, :);
  d = zeros (1, 16);
  for i = 1:16
    d(i) = disc (even(i, :), z, rel);
  end
  s = '';
  for i = find (d == min (d))
    s = [s, ' ', bits(even(i, :))];
  end
  show ('hard decision and winners', [bits(z), ' ->', s], '01000 -> 01010 11000');

  head ('One received word of the (7,4) code');
  y = [0.9, 0.1, -1.0, 0.8, -0.2, -0.9, -1.0];
  z = hard (y);
  rel = abs (y);
  show ('hard decision and syndrome', sprintf ('%s %d', bits (z), syndrome (z)), '0010111 7');
  first = correct (z);
  sent = [0, 1, 1, 0, 0, 1, 1];
  show ('hard decoding gives', bits (first), '0010110');
  show ('its distance from the sent word', sprintf ('%d', sum (first != sent)), '3');
  [rs, order] = sort (rel);
  show ('positions from the least reliable', list ('%d', order), '2 5 4 1 6 3 7');
  show ('Forney''s sum for the hard decoder''s word', ...
        sprintf ('%.1f', sum (1 - rel) + 2 * disc (first, z, rel)), '4.1');
  show ('Forney''s sum for the sent word', ...
        sprintf ('%.1f', sum (1 - rel) + 2 * disc (sent, z, rel)), '2.7');
  count = zeros (1, 8);
  for e = 0:7
    kept = order(e + 1:7);
    count(e + 1) = e + 2 * sum (sent(kept) != z(kept));
  end
  show ('e + 2t for e = 0..7', list ('%d', count), '4 3 2 3 4 5 6 7');
  lam = [rs(1), diff(rs), 1 - rs(7)];
  show ('weights', list ('%.1f', lam), '0.1 0.1 0.6 0.1 0.0 0.1 0.0 0.0');
  show ('weighted average', sprintf ('%.1f', lam * count'), '2.7');
  s = '';
  for t = 1:7
    c = correct (flip (z, t));
    s = [s, sprintf('%d:%s:%.1f ', t, bits (c), disc (c, z, rel))];
  end
  show ('algorithm 1', strtrim (s), ['1:1010101:1.8 2:0110011:0.3 3:0001111:1.8 4:0001111:1.8 ', ...
        '5:0110011:0.3 6:1010101:1.8 7:0010110:1.0']);
  show ('pattern of positions 2 and 5', bits (correct (flip (z, [2, 5]))), '0110011');

  head ('Two words that defeat test patterns');
  ys = [-0.1, -0.2, 1, -0.3, 1, 1, 1; 0.3, -0.4, 1, -0.5, 1, 1, 1];
  stated = {'1.0 1.0 0.6 0.6 4.34', '0.9 1.0 1.0 0.9 4.70'};
  for row = 1:2
    y = ys(row, :);
    z = hard (y);
    rel = abs (y);
    [rs, order] = sort (rel);
    tests = {{1, 2, 3, 4, 5, 6, 7}, {[], order(1)}, {[], order(1:2)}};
    got = zeros (1, 4);
    for a = 1:3
      v = Inf;
      for t = tests{a}
        v = min (v, disc (correct (flip (z, t{1})), z, rel));
      end
      got(a) = v;
    end
    v = Inf;
    for i = 1:16
      v = min (v, disc (code7(i, :), z, rel));
    end
    got(4) = v;
    show (['y = ', list('%g', y)], sprintf ('%s %.2f', list ('%.1f', got), sum ((1 - y) .^ 2)), stated{row});
  end

  head ('Every pattern of three reliability levels on the (7,4) code');
  rels = zeros (3 ^ 7, 7);
  for i = 1:7
    rels(:, i) = mod (floor ((0:3 ^ 7 - 1)' / 3 ^ (7 - i)), 3);
  end
  [sorted, orders] = sort (rels, 2);
  total = 0;
  accepted = 0;
  miss = [0, 0, 0];
  stops = 0;
  for s = 0:7
    z = zeros (1, 7);
    if (s > 0)
      z(s) = 1;
    end
    differ = double (code7 != z);
    values = rels * differ';
    least = min (values, [], 2);
    % index of the codeword that the hard decoder gives for no flip, one flip and two flips
    [~, none] = ismember (correct (z), code7, 'rows');
    single = zeros (1, 7);
    double_ = zeros (7, 7);
    for a = 1:7
      [~, single(a)] = ismember (correct (flip (z, a)), code7, 'rows');
      for b = 1:7
        if (a != b)
          [~, double_(a, b)] = ismember (correct (flip (z, [a, b])), code7, 'rows');
        end
      end
    end
    for row = 1:3 ^ 7
      total += 1;
      v = values(row, :);
      m = least(row);
      low = orders(row, 1);
      two = orders(row, 2);
      one = min (v(single));
      if (s == 0)
        one = min (one, v(none));
      end
      found = [one, min(v(none), v(single(low))), min(v(none), v(double_(low, two)))];
      miss += found > m;
      top = max (rels(row, :));
      good = find (7 * top - sum (rels(row, :)) + 2 * v < 3 * top);
      assert (numel (good) <= 1);
      if (numel (good) == 1)
        accepted += 1;
        assert (v(good) == m && sum (v == m) == 1 && all (found == m));
        kept = orders(row, 3:7);
        assert (2 * v_errors (differ(good, :), 1:7) < 3 || 2 + 2 * v_errors (differ(good, :), kept) < 3);
      end
    end
    for i = 1:16
      need = max (0, 3 - sum (differ(i, :)));
      agree = rels(:, differ(i, :) == 0);
      bound = zeros (3 ^ 7, 1);
      if (need > 0)
        agree = sort (agree, 2);
        bound = sum (agree(:, 1:need), 2);
      end
      pass = values(:, i) <= bound;
      assert (all (values(pass, i) == least(pass)));
      stops += sum (pass);
    end
  end
  show ('cases', sprintf ('%d', total), '17496');
  show ('cases with an accepted word, all found by every method', sprintf ('%d', accepted), '1605');
  show ('cases missed by algorithms 1, 2, 3', list ('%d', miss), '616 1876 2212');
  show ('words that pass the stopping test, all most likely', sprintf ('%d', stops), '20073');

  head ('Ordered statistics on the (7,4) code');
  y = [0.3, 0.4, -0.5, 1.2, 0.9, 1.1, 1.0];
  z = hard (y);
  rel = abs (y);
  [~, order] = sort (-rel);
  show ('positions from the most reliable', list ('%d', order), '4 6 7 5 3 2 1');
  basis = [];
  for p = order
    if (rows (unique (code7(:, [basis, p]), 'rows')) == 2 ^ (numel (basis) + 1))
      basis(end + 1) = p;
    end
  end
  show ('most reliable independent positions', list ('%d', basis), '4 6 7 3');
  s = '';
  names = {'none', '4', '6', '7', '3'};
  for f = 0:4
    want = z(basis);
    if (f > 0)
      want(f) = 1 - want(f);
    end
    [~, i] = ismember (want, code7(:, basis), 'rows');
    c = code7(i, :);
    s = [s, sprintf('%s:%s:%.1f ', names{f + 1}, bits (c), disc (c, z, rel))];
  end
  show ('order 0 and order 1', strtrim (s), ...
        'none:1110000:0.7 4:0111100:2.5 6:0010110:2.0 7:1010101:2.2 3:0000000:0.5');

  head ('Hartmann and Rudolph on the (3,2) code');
  rho = [0.6, -0.5, 0.2];
  q0 = (1 + rho) / 2;
  w = binary (3);
  words = w(mod (sum (w, 2), 2) == 0, :);
  prob = zeros (1, 4);
  s = '';
  for i = 1:4
    prob(i) = prod ((words(i, :) == 0) .* q0 + (words(i, :) == 1) .* (1 - q0));
    s = [s, sprintf('%s:%.2f ', bits (words(i, :)), prob(i))];
  end
  show ('word products', strtrim (s), '000:0.12 011:0.24 101:0.02 110:0.09');
  direct = prob * ((-1) .^ words) / sum (prob);
  others = [rho(2) * rho(3), rho(1) * rho(3), rho(1) * rho(2)];
  dual = (rho + others) / (1 + prod (rho));
  show ('through the codewords', list ('%.4f', direct), '0.5319 -0.4043 -0.1064');
  show ('through the dual words', list ('%.4f', dual), '0.5319 -0.4043 -0.1064');
  show ('three equal values of -0.5', sprintf ('%.4f', (-0.5 + 0.25) / (1 - 0.125)), '-0.2857');
  show ('chance of a 1 there', sprintf ('%.3f', (1 + 2 / 7) / 2), '0.643');

  head ('Threshold decoding on the (7,3) code');
  llr = [-2, 2, 1, 2, 1, -2, -2];
  z = hard (llr);
  t = tanh (abs (llr) / 2);
  a = [2, 4, 6];
  b = [3, 5, 7];
  checks = mod (z(1) + z(a) + z(b), 2);
  show ('hard decision and checks', [bits(z), ' ', bits(checks)], '1000011 111');
  odd = (1 - t(a) .* t(b)) / 2;
  show ('chance of an odd number of errors', list ('%.3f', odd), '0.324 0.324 0.210');
  wt = log ((1 - odd) ./ odd);
  show ('weights', list ('%.3f', wt), '0.735 0.735 1.325');
  show ('vote against the threshold 2', sprintf ('%.3f', sum ((2 * checks - 1) .* wt)), '2.796');
  w = binary (7);
  simplex = w(all (mod (w * code7', 2) == 0, 2), :);
  show ('codewords and dual words', sprintf ('%d %d', rows (simplex), rows (code7)), '8 16');
  mass = exp (((-1) .^ simplex) * llr' / 2);
  exact = log (sum (mass(simplex(:, 1) == 0)) / sum (mass(simplex(:, 1) == 1)));
  show ('LLR of bit 1 from the threshold rule', sprintf ('%.3f', llr(1) + sum (wt)), '0.796');
  show ('LLR of bit 1 from the codewords', sprintf ('%.3f', exact), '-0.764');
  r = tanh (llr / 2);
  top = 0;
  bottom = 0;
  for i = 1:16
    h = code7(i, :);
    bottom += prod (r(h == 1));
    h(1) = 1 - h(1);
    top += prod (r(h == 1));
  end
  show ('LLR of bit 1 from the dual words', sprintf ('%.3f', 2 * atanh (top / bottom)), '-0.764');

  head ('Numbers of candidates');
  show ('(7,4) with d = 3', numbers (7, 4, 3), '16 2 7 2 2 5 11 8');
  show ('(15,7) with d = 5', numbers (15, 7, 5), '128 3 105 4 3 8 29 256');
  show ('(31,16) with d = 7', numbers (31, 16, 7), '65536 4 4495 8 4 17 137 32768');

  head ('The (15,7) code');
  g = zeros (7, 15);
  for i = 1:7
    g(i, i:i + 8) = [1, 1, 1, 0, 1, 0, 0, 0, 1];
  end
  weights = sum (mod (binary (7) * g, 2), 2);
  s = '';
  for v = unique (weights)'
    s = [s, sprintf('%d:%d ', v, sum (weights == v))];
  end
  show ('weights', strtrim (s), '0:1 5:18 6:30 7:15 8:15 9:30 10:18 15:1');
  show ('ratio of the squared radii in dB', sprintf ('%.2f', 10 * log10 (5 / 3)), '2.22');
  here = fileparts (mfilename ('fullpath'));
  text = strsplit (strtrim (fileread (fullfile (here, '..', 'data', 'ch72', 'simulation.txt'))), "\n");
  record = [];
  for i = 1:numel (text)
    if (text{i}(1) != '#')
      record(end + 1, :) = sscanf (text{i}, '%d')';
    end
  end
  show ('words at each Eb/N0', list ('%d', unique (record(:, 2))), '1000000');
  rates = {'469.59 280.06 224.37 223.37', '469.19', '42.4'; ...
           '348.10 172.86 130.00 129.22', '348.44', '55.7'; ...
           '230.97 90.50 62.68 62.29', '231.77', '69.8'; ...
           '133.85 37.70 23.84 23.67', '133.53', '82.6'; ...
           '64.21 11.83 6.94 6.87', '64.03', '92.1'; ...
           '24.64 2.61 1.37 1.36', '24.38', '97.3'};
  inside = 0;
  under = 0;
  widest = 0;
  for i = 1:6
    db = record(i, 1);
    n = record(i, 2);
    v = record(i, 3:6);
    % the small addition moves an exact half, such as 348.095, up on every machine
    show (sprintf ('failures per thousand words at %d dB', db), list ('%.2f', 1000 * v / n + 1e-9), rates{i, 1});
    ebn0 = 10 ^ (db / 10);
    p = q_function (sqrt (2 * 7 / 15 * ebn0));
    exact = 1 - (1 - p) ^ 15 - 15 * p * (1 - p) ^ 14 - 105 * p ^ 2 * (1 - p) ^ 13;
    show (sprintf ('exact hard-decision value at %d dB', db), sprintf ('%.2f', 1000 * exact), rates{i, 2});
    [lo, hi] = wilson (v(1), n);
    inside += lo <= exact && exact <= hi;
    bound = sum (q_function (sqrt (2 * weights(weights > 0) * 7 / 15 * ebn0)));
    [lo, hi] = wilson (v(4), n);
    under += lo <= bound;
    show (sprintf ('order-0 words that pass the stopping test at %d dB, percent', db), ...
          sprintf ('%.1f', 100 * record(i, 9) / n), rates{i, 3});
    for k = v
      [lo, hi] = wilson (k, n);
      widest = max (widest, (hi - lo) / 2 / (k / n));
    end
  end
  show ('levels where the exact value lies in the interval', sprintf ('%d', inside), '6');
  show ('levels where the union bound does not contradict the ml interval', sprintf ('%d', under), '6');
  show ('widest half-width as a share of the rate, percent', sprintf ('%.1f', 100 * widest), '5.3');
  [a, b] = wilson (record(4, 6), record(4, 2));
  [c, d] = wilson (record(6, 3), record(6, 2));
  show ('intervals for ml at 3 dB and hard decisions at 5 dB', list ('%.2f', 1000 * [a, b, c, d]), ...
        '23.38 23.97 24.34 24.94');
  show ('words where algorithm 2 and order 1 are less likely than ml at 5 dB', ...
        sprintf ('%d %d', record(6, 7), record(6, 8)), '1564 20');
  printf ('All chapter 72 numbers reproduced.\n');
end

function k = v_errors (differ, kept)
  k = sum (differ(kept));
end

main ();
