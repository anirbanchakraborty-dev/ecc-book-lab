% Reproduce the numbers in chapter 103 of Error Correction Coding, "Belief Propagation".
%
% It prints the same lines as python/ch103_belief_propagation.py and stops with an error at the first
% difference from the chapter. The stated values are read from the CHAPTER block of that script, and
% everything beside them is computed here by another form of the check rule: the inputs of a check are
% combined two at a time by the smaller size and two logarithms, where the Python script adds up the
% function phi. The messages of an iteration are held in two tables shaped like the parity-check
% matrix. The simulated counts are read from data/ch103. It needs GNU Octave 7 or later and no packages.
%
%   octave --no-window-system --norc --quiet octave/ch103_belief_propagation.m

1;

function check (label, value)
  persistent chapter
  if (isempty (chapter))
    here = fileparts (mfilename ('fullpath'));
    text = fileread (fullfile (here, '..', 'python', 'ch103_belief_propagation.py'));
    pairs = regexp (text, '^    "([^"\n]+)": "([^"\n]*)",$', 'tokens', 'lineanchors');
    chapter = containers.Map ();
    for i = 1:numel (pairs)
      chapter(pairs{i}{1}) = pairs{i}{2};
    end
  end
  stated = chapter(label);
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

function s = reals (values, digits = 3)
  form = sprintf ('%%.%df', digits);
  s = strjoin (arrayfun (@(v) sprintf (form, v + 0), values(:).', 'UniformOutput', false), ' ');
end

function s = bits (values)
  s = char ('0' + (values(:).' < 0));
end

function s = yes (truth)
  s = {'no', 'yes'}{truth + 1};
end

function out = records (folder, name)
  here = fileparts (mfilename ('fullpath'));
  out = dlmread (fullfile (here, '..', 'data', folder, [name '.txt']), ' ', 1, 0);
end

function H = table_of (rows, n)
  H = zeros (size (rows, 1), n);
  for i = 1:size (rows, 1)
    H(i, rows(i, :)) = 1;
  end
end

function H = long_matrix ()
  all_ = records ('ch101', 'large');
  entry = all_(3, :);
  orders = [0:1007; entry(end - 2015:end - 1008); entry(end - 1007:end)];
  H = zeros (504, 1008);
  for b = 1:3
    H(sub2ind (size (H), (b - 1) * 168 + floor (orders(b, :) / 6) + 1, 1:1008)) = 1;
  end
end

function r = rank2 (H)
  R = logical (H);
  r = 0;
  for j = 1:columns (R)
    p = find (R(r + 1:end, j), 1);
    if (isempty (p))
      continue
    end
    r += 1;
    R([r, r + p - 1], :) = R([r + p - 1, r], :);
    others = r + find (R(r + 1:end, j));
    R(others, :) = xor (R(others, :), R(r, :));
    if (r == rows (R))
      break
    end
  end
end

function W = words (H)
  n = columns (H);
  P = mod (floor ((0:2 ^ n - 1) ./ (2 .^ (0:n - 1).')), 2);
  W = P(:, all (mod (H * P, 2) == 0, 1));
end

function v = phi (x)
  v = log1p (2 ./ expm1 (x));
end

function z = two (x, y)
  % The ratio of the sum of two independent bits, from the smaller size and two logarithms.
  z = sign (x) .* sign (y) .* min (abs (x), abs (y)) + log1p (exp (-abs (x + y))) - log1p (exp (-abs (x - y)));
end

function z = box (values)
  z = values(1);
  for v = values(2:end)
    z = two (z, v);
  end
end

function [there, back, totals] = iterate (H, ratios, rounds)
  % Page t of the two tables and column t of the totals belong to iteration t.
  there = back = zeros ([size(H), rounds]);
  totals = zeros (columns (H), rounds);
  last = zeros (size (H));
  for t = 1:rounds
    there(:, :, t) = H .* (ratios(:).' + sum (last, 1) - last);
    last = zeros (size (H));
    for i = 1:rows (H)
      at = find (H(i, :));
      for j = at
        last(i, j) = box (there(i, at(at != j), t));
      end
    end
    back(:, :, t) = last;
    totals(:, t) = ratios(:) + sum (last, 1).';
  end
end

function s = satisfied (H, values)
  s = all (mod (H * (values(:) < 0), 2) == 0);
end

function [L, best] = exact (H, ratios)
  W = words (H);
  score = (1 - 2 * W).' * ratios(:) / 2;
  p = exp (score - max (score));
  L = log (((1 - W) * p) ./ (W * p));
  [~, at] = max (score);
  best = char ('0' + W(:, at).');
end

function first = first_exact (H, ratios, rounds)
  L = exact (H, ratios);
  [~, ~, totals] = iterate (H, ratios, rounds);
  [~, first] = max (abs (totals - L) < 1e-9, [], 2);
end

function opening (H, L)
  head ('One iteration');
  check ('ratios of the opening word', reals (L, 1));
  check ('hard decisions', bits (L));
  check ('checks that fail', 'ABCD'(mod (H * (L(:) < 0), 2) == 1));
  h = tanh (L / 2);
  check ('half tanh of bits 1 and 3, product', reals ([h(1), h(3), h(1) * h(3)], 4));
  check ('half tanh of bits 4 and 6, product', reals ([h(4), h(6), h(4) * h(6)], 4));
  [~, back, totals] = iterate (H, L, 1);
  for i = 1:4
    check (['check ' 'ABCD'(i) ' to its bits'], reals (back(i, H(i, :) == 1)));
  end
  check ('totals after one iteration', reals (totals));
  check ('word after one iteration, satisfied', [bits(totals) ' ' yes(satisfied (H, totals))]);
  [truth, best] = exact (H, L);
  check ('exact ratios, most likely word', [reals(truth) ' ' best]);
end

function rules (H, L)
  head ('Rules');
  p = 1 ./ (1 + exp (abs (L([1, 3]))));
  check ('chance that bits 1 and 3 are read wrong', reals (p, 4));
  ones_ = 1 ./ (1 + exp (L([1, 3])));                           % the chance of a 1, straight from the ratio
  even = (1 - ones_(1)) * (1 - ones_(2)) + ones_(1) * ones_(2);
  check ('sum of bits 1 and 3 even, directly and by the lemma', reals ([even, (1 + prod (1 - 2 * ones_)) / 2], 4));
  check ('ratio of that sum', reals (log (even / (1 - even))));
  there = iterate (H, L, 2);
  check ('bit 2 to A and to C in iteration 2', reals ([there(1, 2, 2), there(3, 2, 2)]));
end

function trees ()
  head ('Without cycles');
  H = table_of ([1 2 3; 3 4 5; 5 6 7], 7);
  L = 4 * [0.7 1.2 -0.3 0.5 0.9 -0.1 1.4];
  check ('chain, ratios', reals (L, 1));
  [truth, best] = exact (H, L);
  check ('chain, code words', sprintf ('%d', columns (words (H))));
  check ('chain, exact', reals (truth));
  check ('chain, hard decisions, exact signs, most likely word', [bits(L) ' ' bits(truth) ' ' best]);
  [~, ~, totals] = iterate (H, L, 4);
  for t = 1:4
    check (sprintf ('chain, iteration %d', t), reals (totals(:, t)));
  end
  check ('chain, first exact iteration of each bit', reals (first_exact (H, L, 4), 0));
end

function cycles (H, L)
  head ('With cycles');
  truth = exact (H, L);
  [~, ~, totals] = iterate (H, L, 50);
  for t = [2 5 10 20 50]
    check (sprintf ('opening word, iteration %d', t), reals (totals(:, t)));
  end
  check ('bit 1, exact chance that it is a 0', sprintf ('%.1e', 1 / (1 + exp (-truth(1)))));
  check ('bit 1, chance claimed after 10 iterations', sprintf ('%.1e', 1 / (1 + exp (-totals(1, 10)))));
  L = 4 * [1.2 0.8 1.2 2.4 -1.8 -0.5];
  [truth, best] = exact (H, L);
  [~, ~, totals] = iterate (H, L, 50);
  halt = 1;
  while (! satisfied (H, totals(:, halt)))
    halt += 1;
  end
  check ('astray, hard decisions', bits (L));
  check ('astray, exact, most likely word', [reals(truth) ' ' best]);
  check ('astray, totals of iterations 1 and 2', [reals(totals(:, 1)) ' / ' reals(totals(:, 2))]);
  check ('astray, stops in iteration, word', sprintf ('%d %s', halt, bits (totals(:, halt))));
  check ('astray, word without the test after 50', bits (totals(:, 50)));
  signs = 1 - 2 * ([best; bits(totals(:, halt))] - '0');
  check ('astray, correlations of the two words', reals (signs * L.', 1));
  L = 4 * [0.4 0.1 1.3 0.5 0.2 -0.7];
  [truth, best] = exact (H, L);
  [~, ~, totals] = iterate (H, L, 1000);
  check ('stuck, exact, most likely word', [reals(truth) ' ' best]);
  check ('stuck, iterations that pass the test', sprintf ('%d', sum (all (mod (H * (totals < 0), 2) == 0, 1))));
  check ('stuck, totals of iteration 1000', reals (totals(:, end)));
  check ('stuck, signs exact and after 1000', [bits(truth) ' ' bits(totals(:, end))]);
end

function symmetry (H, L)
  head ('Symmetry');
  turned = L .* (1 - 2 * ('110011' - '0'));
  [~, ~, one] = iterate (H, L, 50);
  [~, ~, other] = iterate (H, turned, 50);
  check ('opening word turned to all zeros, totals', reals (other(:, 1)));
  check ('sizes agree in all 50 iterations', yes (max (max (abs (abs (one) - abs (other)))) < 1e-9));
end

function erasures (H)
  head ('Erasures');
  for start = {'??00?1', '??0?11'}
    known = (start{1} == '0') - (start{1} == '1');
    back = zeros (4, 6);
    seen = {};
    do
      there = H .* sign (known + sum (back, 1) - back);
      for i = 1:4
        at = find (H(i, :));
        back(i, at) = [prod(there(i, at([2 3]))), prod(there(i, at([1 3]))), prod(there(i, at([1 2])))];
      end
      now_ = sign (known + sum (back, 1));
      seen{end + 1} = '1?0'(now_ + 2);
    until (all (now_) || (numel (seen) > 1 && strcmp (seen{end}, seen{end - 1})))
    check (['from ' start{1}], strjoin (seen, ' '));
  end
end

function k = table (k)
  % A lookup table for phi on 5-bit sizes that count quarters.
  x = k;
  k(:) = 31;
  k(x > 0) = min (31, floor (4 * phi (x(x > 0) / 4) + 0.5));
end

function saturation ()
  head ('Saturation');
  check ('tanh of 20 is 1 in double precision', yes (tanh (20) == 1));
  check ('first whole ratio whose half tanh is 1', sprintf ('%d', find (tanh ((1:99) / 2) == 1, 1)));
  check ('ratios 40 and 40 by phi, 40 less ln 2', reals ([phi(2 * phi (40)), 40 - log(2)]));
  v = phi ([3.6 2.8]);
  check ('phi of 3.6 and 2.8, sum, phi of the sum', [reals([v, sum(v)], 4) ' ' reals(phi (sum (v)))]);
  check ('phi of 0.1, 1, 3, 8, 40', strjoin (arrayfun (@(x) sprintf ('%.2e', phi (x)), [0.1 1 3 8 40], 'UniformOutput', false), ' '));
  check ('largest answer of a check of weight 6, inputs clipped at 5, 10 and 20', ...
         reals (arrayfun (@(c) box (c * ones (1, 5)), [5 10 20])));
  once = table (0:31);
  twice = table (once);
  check ('table, sizes sent to zero from', sprintf ('%.2f', (find (once == 0, 1) - 1) / 4));
  check ('table, sizes left after two passes', reals (unique (twice) / 4, 2));
  check ('table, sizes that return unchanged', sprintf ('%d of 32', sum (twice == 0:31)));
end

function s = rate (k, n)
  z = 1.96;
  p = k / n;
  centre = (p + z * z / (2 * n)) / (1 + z * z / n);
  half = z * sqrt (p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n);
  s = sprintf ('%.5f (%.5f to %.5f)', p, max (centre - half, 0), centre + half);
end

function s = bit_rate (count, squares, n, len)
  half = 1.96 * sqrt ((squares - count * count / n) / n / n) / len;
  s = sprintf ('%.2e +- %.1e', count / n / len, half);
end

function s = paired (joint, a, b, n)
  % Decoders a and b, counted from 1. Entry x of the joint counts has bit a - 1 set when a was wrong.
  x = 0:numel (joint) - 1;
  more = sum (joint(bitget (x, a) == 1 & bitget (x, b) == 0));
  fewer = sum (joint(bitget (x, b) == 1 & bitget (x, a) == 0));
  half = 1.96 * sqrt (more + fewer - (more - fewer) ^ 2 / n) / n;
  s = sprintf ('%d %d %.5f +- %.5f', more, fewer, (more - fewer) / n, half);
end

function runs (H)
  head ('Simulation');
  check ('long code, edges, dimension', sprintf ('%d %d', nnz (H), 1008 - rank2 (H)));
  R = records ('ch103', 'large');
  names = {'flip all', 'flip most', 'serial', 'A'};
  for v = R.'
    tag = sprintf ('%.1f dB, ', v(1) / 100);
    n = v(2);
    each = reshape (v(3:32), 6, 5);
    joint = v(33:64).';
    check ([tag 'wrong words of flip all, flip most, serial, A, belief propagation, sent'], reals ([each(1, :), n], 0));
    check ([tag 'belief propagation, words, iterations'], sprintf ('%s %.1f', rate (each(1, 5), n), each(5, 5) / n));
    if (each(1, 5) >= 50)
      check ([tag 'belief propagation, bits'], bit_rate (each(3, 5), each(4, 5), n, 1008));
    end
    [least, best] = min (each(1, 1:4));
    check ([tag 'best hard decoder, words'], [names{best} ' ' rate(least, n)]);
    check ([tag 'only it wrong, only belief propagation wrong, difference'], paired (joint, best, 5, n));
  end
  check ('long code, words sent', sprintf ('%d', sum (R(:, 2))));
  check ('long code, wrong words that satisfy every check', sprintf ('%d', sum (sum (R(:, 4:6:28)))));
  check ('long code, words that belief propagation loses and some other decoder does not', sprintf ('%d', sum (sum (R(:, 49:63)))));
end

function short ()
  head ('Short code');
  names = {'belief propagation', 'most likely word', 'exact bits'};
  for v = records ('ch103', 'small').'
    tag = sprintf ('short, %.1f dB, ', v(1) / 100);
    n = v(2);
    for d = 1:3
      c = v(6 * d - 3:6 * d + 2);
      check ([tag names{d} ', words'], rate (c(1), n));
      check ([tag names{d} ', bits'], bit_rate (c(3), c(4), n, 20));
      if (d == 1)
        check ([tag 'undetected, failures, share'], sprintf ('%d %d %.3f', c(2), c(1) - c(2), c(2) / c(1)));
      end
    end
    check ([tag 'belief propagation against most likely'], paired (v(21:28).', 1, 2, n));
  end
end

function clips ()
  head ('Clipping');
  sizes = [5 10 20 100];
  for v = records ('ch103', 'clip').'
    tag = sprintf ('%.1f dB, ', v(1) / 100);
    n = v(2);
    for d = 1:4
      check (sprintf ('%sclip %d, words', tag, sizes(d)), rate (v(6 * d - 3), n));
    end
    for d = 1:3
      check (sprintf ('%sclip %d against 100', tag, sizes(d)), paired (v(27:42).', d, 4, n));
    end
    check ([tag 'share of words that reach 100'], sprintf ('%.5f', v(26) / n));
  end
end

function c = costs (each_bit, each_check, q)
  % Counted node by node from the number of edges at every bit and at every check.
  c.edges = sum (each_bit);
  c.checks = numel (each_check);
  c.lookups = 2 * sum (each_check);
  c.sums = sum (2 * each_check - 1);
  c.signs = sum (2 * each_check - 1);
  c.totals = sum (2 * each_bit);
  c.test = sum (each_check - 1);
  c.wires = 2 * c.edges * q;
  c.stored = c.edges * q;
  c.ratios = numel (each_bit) * q;
end

function hardware (H)
  head ('Hardware');
  c = costs (sum (H, 1), sum (H, 2), 6);
  check ('edges, checks', sprintf ('%d %d', c.edges, c.checks));
  check ('lookups', sprintf ('%d', c.lookups));
  check ('adders in the checks', sprintf ('%d', c.sums));
  check ('exclusive ors in the checks', sprintf ('%d', c.signs));
  check ('adders at the bits', sprintf ('%d', c.totals));
  check ('exclusive ors in the test', sprintf ('%d', c.test));
  check ('message bits in an iteration', sprintf ('%d', c.wires));
  check ('message bits stored, ratio bits stored', sprintf ('%d %d', c.stored, c.ratios));
  check ('adders per edge', sprintf ('%.2f', (c.sums + c.totals) / c.edges));
  check ('bits of table, one for every lookup', sprintf ('%d %d', 32 * 5, 32 * 5 * c.lookups));
  R = records ('ch103', 'large');
  at = find (R(:, 1) == 250);
  check ('message bits for a word at 2.5 dB', sprintf ('%.0f', R(at, 31) / R(at, 2) * c.wires));
end

function examples (H, L)
  head ('Examples and exercises');
  h = tanh ([2 -1 3] / 2);
  check ('three inputs, half tanh, product, ratio', [reals([h, prod(h)], 4) ' ' reals(2 * atanh (prod (h)))]);
  check ('three inputs, two at a time', reals ([two(2, -1), two(two (2, -1), 3)]));
  check ('one weak input', reals ([box([0.1 8 8]), box([1 8 8])], 4));
  [there, back] = iterate (H, L, 2);
  check ('iteration 2, into A, out of A', [reals(there(1, 1:3, 2)) ' / ' reals(back(1, 1:3, 2))]);
  c = costs (4 * ones (1, 2000), 8 * ones (1, 1000), 5);
  check ('length 2000, edges, checks, lookups, adders, message bits', ...
         sprintf ('%d %d %d %d %d', c.edges, c.checks, c.lookups, c.sums + c.totals, c.wires));
  check ('exercise, ratios 1.5 and -0.5', reals (two (1.5, -0.5)));
  check ('exercise, 10 and 10', reals (two (10, 10)));
  sent = [1; 2];
  out = cell (1, 4);
  for t = 1:4
    sent = [1; 2] + flipud (sent);
    out{t} = sprintf ('%d,%d', sent);
  end
  check ('exercise, messages of bits 1 and 2 in iterations 2 to 5', strjoin (out, ' '));
  chain = table_of ((1:2:9).' + (0:2), 11);
  check ('exercise, five checks in a chain, first exact iteration', reals (first_exact (chain, 1 + (0:10) / 10, 6), 0));
  c = costs (3 * ones (1, 1008), 6 * ones (1, 504), 4);
  check ('exercise, messages of 4 bits', sprintf ('%d %d', c.wires, c.stored + c.ratios));
end

small = table_of ([1 2 3; 1 4 5; 2 4 6; 3 5 6], 6);
first = 4 * [-0.9 0.2 0.7 1.1 -0.6 -1.2];
large = long_matrix ();
opening (small, first);
rules (small, first);
trees ();
cycles (small, first);
symmetry (small, first);
erasures (small);
saturation ();
runs (large);
short ();
clips ();
hardware (large);
examples (small, first);
printf ('All chapter 103 numbers reproduced.\n');
