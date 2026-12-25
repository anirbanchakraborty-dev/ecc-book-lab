% Reproduce the numbers in chapter 91 of Error Correction Coding, "BCJR and MAP Decoding".
%
%   octave --no-window-system --norc --quiet octave/ch91_bcjr_and_map_decoding.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch91_bcjr_and_map_decoding.py and prints the same lines, which tools/compare-routes.sh checks.
%
% A trellis is a cell array with one matrix for each tick, whose rows are the branches as state before,
% state after, input bit and two outputs. The passes work on many received words at once, one in each row,
% so column s + 1 of a table belongs to state s. Checks that the Python script makes with fractions are
% made here on whole numbers that stay below 2^53, so they are exact as well.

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

function s = listed (form, values)
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function s = truth (value)
  names = {'False', 'True'};
  s = names{value + 1};
end

function s = fractions (over, under)
  s = strjoin (arrayfun (@(v) sprintf ('%d/%d', v / gcd (v, under), under / gcd (v, under)), over(:).', ...
                         'UniformOutput', false), ' ');
end

function s = grouped (value)
  s = regexprep (sprintf ('%d', value), '(\d)(?=(\d{3})+$)', '$1,');
end

function s = grouped_list (values)
  s = strjoin (arrayfun (@grouped, values(:).', 'UniformOutput', false), ' ');
end

function s = digits (bits)
  s = char (bits(:).' + '0');
end

function s = states (numbers)
  live = find (numbers > 0);
  s = strjoin (arrayfun (@(i) sprintf ('%s:%d', dec2bin (i - 1, 2), numbers(i)), live, ...
                         'UniformOutput', false), ' ');
end

function M = patterns (k)
  % all rows of k bits, in the order of the numbers they spell
  M = mod (floor ((0:2^k-1)' ./ 2 .^ (k-1:-1:0)), 2);
end

function T = recursive (k)
  % the recursive systematic encoder with k message bits and two tail bits
  T = cell (1, k + 2);
  alive = 0;
  for t = 1:k+2
    B = zeros (0, 5);
    for s = alive
      newer = floor (s / 2);
      older = mod (s, 2);
      inputs = 0:1;
      if (t > k)
        inputs = older;
      end
      for u = inputs
        w = mod (u + older, 2);
        B(end+1, :) = [s, 2 * w + newer, u, u, mod(w + newer + older, 2)];
      end
    end
    T{t} = B;
    alive = unique (B(:, 2))';
  end
end

function T = shift_register (k, g1, g2, m)
  % the encoder without feedback, whose generators are the masks of m + 1 taps, newest bit first
  T = cell (1, k + m);
  alive = 0;
  for t = 1:k+m
    B = zeros (0, 5);
    inputs = 0:1;
    if (t > k)
      inputs = 0;
    end
    for s = alive
      for u = inputs
        register = u * 2^m + s;
        a = mod (sum (bitget (bitand (register, g1), 1:m+1)), 2);
        b = mod (sum (bitget (bitand (register, g2), 1:m+1)), 2);
        B(end+1, :) = [s, floor(register / 2), u, a, b];
      end
    end
    T{t} = B;
    alive = unique (B(:, 2))';
  end
end

function [bits, out] = words (T)
  % every path from state 0, sorted by its input bits
  state = 0;
  bits = zeros (1, 0);
  out = zeros (1, 0);
  for t = 1:numel (T)
    B = T{t};
    next = zeros (0, 1);
    nb = zeros (0, t);
    no = zeros (0, 2 * t);
    for i = 1:numel (state)
      for r = find (B(:, 1) == state(i))'
        next(end+1, 1) = B(r, 2);
        nb(end+1, :) = [bits(i, :), B(r, 3)];
        no(end+1, :) = [out(i, :), B(r, 4:5)];
      end
    end
    state = next;
    bits = nb;
    out = no;
  end
  [bits, order] = sortrows (bits);
  out = out(order, :);
end

function W = weights (T, received, both, one, none)
  % the channel's factor of every branch, one row for each received word
  W = cell (size (T));
  for t = 1:numel (T)
    B = T{t};
    wrong = (received(:, 2*t-1) ~= B(:, 4)') + (received(:, 2*t) ~= B(:, 5)');
    values = [both, one, none];
    W{t} = reshape (values(wrong + 1), size (wrong));
  end
end

function [F, B, S, count] = bcjr (T, k, W, prior, last)
  % F and B hold the numbers of every row, state and tick, and S the sums for 0 and 1 of every message bit.
  % prior(1:2, i) are the factors of message bit i for the values 0 and 1. count holds products,
  % additions, divisions and kept forward numbers for one row.
  n = numel (T);
  R = rows (W{1});
  size1 = max (cellfun (@(b) max (max (b(:, 1:2))), T)) + 1;
  G = W;
  for t = 1:k
    G{t} = W{t} .* prior(T{t}(:, 3)' + 1, t)';
  end
  F = zeros (R, size1, n + 1);
  F(:, 1, 1) = 1;
  count = [0, 0, 0, 0];
  for t = 1:n
    E = T{t};
    seen = false (1, size1);
    for r = 1:rows (E)
      F(:, E(r, 2)+1, t+1) += F(:, E(r, 1)+1, t) .* G{t}(:, r);
      count(1:2) += [1, seen(E(r, 2)+1)];
      seen(E(r, 2)+1) = true;
    end
  end
  B = zeros (R, size1, n + 1);
  B(:, 1:numel (last), n+1) = repmat (last, R, 1);
  S = zeros (R, 2, k);
  for t = n:-1:1
    E = T{t};
    seen = false (1, size1);
    pair = false (1, 2);
    for r = 1:rows (E)
      behind = G{t}(:, r) .* B(:, E(r, 2)+1, t+1);
      B(:, E(r, 1)+1, t) += behind;
      count(1:2) += [1, seen(E(r, 1)+1)];
      seen(E(r, 1)+1) = true;
      if (t <= k)
        S(:, E(r, 3)+1, t) += F(:, E(r, 1)+1, t) .* behind;
        count(1:2) += [1, pair(E(r, 3)+1)];
        pair(E(r, 3)+1) = true;
      end
    end
    if (t <= k)
      count(3:4) += [1, sum(seen)];
    end
  end
end

function p = shares (S)
  % the probability of a 1, one column for each message bit
  p = permute (S(:, 2, :) ./ (S(:, 1, :) + S(:, 2, :)), [1, 3, 2]);
end

function L = ratios (S)
  % the log-likelihood ratios, positive when 0 is the likelier value
  L = permute (log (S(:, 1, :) ./ S(:, 2, :)), [1, 3, 2]);
end

function opening ()
  head ('One word, three bits');
  words3 = [0 0 0; 0 1 1; 1 0 1; 1 1 0];
  wrong = [1, 1, 1];
  right = [3, 4, 4];
  weigh = @(w, read) prod (wrong .* (w ~= read) + right .* (w == read), 2);
  c = weigh (words3, [1 0 0]);
  show ('probability of reading 100 from each word', fractions (c, 100), '4/25 1/100 3/25 3/25');
  total = sum (c);
  show ('probability of each word given 100', fractions (c, total), '16/41 1/41 12/41 12/41');
  ones1 = sum (c .* words3, 1);
  show ('probability of a 1 in each bit', fractions (ones1, total), '24/41 13/41 13/41');
  show ('the same as decimals', listed ('%.3f', ones1 / total), '0.585 0.317 0.317');
  cost = @(a, c) sum (sum (c .* (words3 ~= a)));
  both = [cost([0 0 0], c), cost([1 0 0], c)];
  show ('wrong bits on average, 000 and 100', fractions (both, total), '50/41 43/41');
  show ('the same as decimals', listed ('%.3f', both / total), '1.220 1.049');
  held = true;
  for read = patterns (3)'
    c = weigh (words3, read');
    ones1 = sum (c .* words3, 1);
    least = min (cellfun (@(a) cost (a, c), num2cell (patterns (3), 2)));
    held = held && least == sum (min (ones1, sum (c) - ones1));
  end
  show ('no answer has fewer wrong bits on average, all 8 readings', truth (held), 'True');
  show ('decimal digits of 2 to the power 1,000', sprintf ('%d', floor (1000 * log10 (2)) + 1), '302');
end

function r = received ()
  r = [0 1 0 1 0 1 0 0 0 0];
end

function [T, S] = small_trellis ()
  head ('The small trellis');
  T = recursive (3);
  [bits, out] = words (T);
  s = arrayfun (@(i) sprintf ('%s:%s', digits (bits(i, 1:3)), digits (out(i, :))), 1:8, 'UniformOutput', false);
  show ('the eight words', strjoin (s, ' '), ...
        ['000:0000000000 001:0000110111 010:0011011100 011:0011101011 ' ...
         '100:1101000111 101:1101110000 110:1110011011 111:1110101100']);
  [~, longer] = words (recursive (4));
  [~, plain] = words (shift_register (4, 5, 7, 2));
  show ('four message bits give the words of chapter 83', truth (isequal (sortrows (longer), sortrows (plain))), 'True');
  show ('branches at each tick', listed ('%d', cellfun (@rows, T)), '2 4 8 4 2');
  [F, B, S] = bcjr (T, 3, weights (T, received (), 81, 9, 1), ones (2, 3), 1);
  stated = {'00:1', '00:9 10:9', '00:81 01:729 10:81 11:9', '00:7290 01:6570 10:7290 11:810', ...
            '00:597060 01:72900', '00:48434760'};
  for t = 1:6
    show (sprintf ('forward, tick %d', t - 1), states (F(1, :, t)), stated{t});
  end
  stated = {'00:48434760', '00:591300 10:4790340', '00:59130 01:59130 10:6570 11:810', ...
            '00:6561 01:81 10:9 11:9', '00:81 01:1', '00:1'};
  for t = 1:6
    show (sprintf ('backward, tick %d', t - 1), states (B(1, :, t)), stated{t});
  end
  show ('sum of the products of each tick', listed ('%d', sum (F .* B, 2)), ...
        '48434760 48434760 48434760 48434760 48434760 48434760');
  s = arrayfun (@(i) sprintf ('%d %d', S(1, 1, i), S(1, 2, i)), 1:3, 'UniformOutput', false);
  show ('sums for 0 and 1', strjoin (s, '  '), '5321700 43113060  47895300 539460  5380020 43054740');
  show ('probability of a 1', listed ('%.4f', shares (S)), '0.8901 0.0111 0.8889');
  prices = sum (out ~= received (), 2);
  mass = 9 .^ (10 - prices);
  direct = [sum(mass .* (1 - bits(:, 1:3)), 1); sum(mass .* bits(:, 1:3), 1)];
  show ('the same sums over the eight words', truth (isequal (direct, permute (S, [2, 3, 1]))), 'True');
  show ('differences of the eight words', listed ('%d', prices), '3 6 4 7 5 2 6 7');
  show ('probability of the received word', sprintf ('%.6f', sum (mass) / 1e10 / 8), '0.000605');
  show ('the probability of 101 itself', sprintf ('%.4f', 9^8 / sum (mass)), '0.8888');
end

function theorems (T)
  head ('The theorems on all 1,024 received words');
  prior = [5 7 2; 5 3 8];
  [bits, out] = words (T);
  Y = patterns (10);
  W = weights (T, Y, 81, 9, 1);
  [~, ~, S] = bcjr (T, 3, W, prior, 1);
  direct = zeros (size (S));
  for w = 1:8
    mass = 9 .^ (10 - sum (Y ~= out(w, :), 2)) * prod (prior(sub2ind ([2, 3], bits(w, 1:3) + 1, 1:3)));
    for i = 1:3
      direct(:, bits(w, i)+1, i) += mass;
    end
  end
  show ('the two passes equal the sum over the words', truth (isequal (direct, S)), 'True');
  V = W;
  for t = 1:5
    V{t} = W{t} * (t + 1);
  end
  [~, ~, other] = bcjr (T, 3, V, prior, 1);
  show ('scaling a tick leaves every probability', truth (isequal (S * 720, other)), 'True');
  split = true;
  for i = 1:3
    changed = Y;
    changed(:, 2*i-1) = 1 - Y(:, 2*i-1);
    fresh = prior;
    fresh(:, i) = [2; 1];
    [~, ~, moved] = bcjr (T, 3, weights (T, changed, 81, 9, 1), fresh, 1);
    split = split && isequal (rest (S(:, :, i), prior(:, i), Y(:, 2*i-1)), ...
                              rest (moved(:, :, i), fresh(:, i), changed(:, 2*i-1)));
  end
  show ('the third part ignores the bit''s own prior and value', truth (split), 'True');
end

function r = rest (S, prior, value)
  % the two sums after the prior and the systematic value have been divided out
  r = S ./ prior' ./ [9 .^ (value == 0), 9 .^ (value == 1)];
end

function splitting (S)
  head ('Three parts of the output');
  total = ratios (S);
  y = received ();
  channel = log (9) * (1 - 2 * y(1:2:5));
  show ('output ratios', listed ('%.3f', total), '-2.092 4.486 -2.080');
  show ('the ratio of one received bit', sprintf ('%.3f', log (9)), '2.197');
  show ('channel parts', listed ('%.3f', channel), '2.197 2.197 2.197');
  show ('extrinsic parts', listed ('%.3f', total - channel), '-4.289 2.289 -4.277');
end

function [last, power] = long_run (rounded, normal)
  k = 1000;
  now = rounded ([1, 0, 0, 0]);
  last = 'None';
  power = 0;
  T = shift_register (k, 5, 7, 2);
  for t = 1:k+2
    pair = mod (2 * (t - 1) + [0, 1], 10) == 9;
    E = T{t};
    new = rounded (zeros (1, 4));
    half = 0.5;
    if (t > k)
      half = 1;
    end
    for r = 1:rows (E)
      wrong = (E(r, 4) ~= pair(1)) + (E(r, 5) ~= pair(2));
      g = rounded (half * [0.81, 0.09, 0.01](wrong + 1));
      new(E(r, 2)+1) += now(E(r, 1)+1) * g;
    end
    if (normal)
      total = sum (double (new));
      power += log10 (total);
      new = rounded (double (new) / total);
    end
    now = new;
    if (! any (now) && strcmp (last, 'None'))
      last = sprintf ('%d', t);
    end
  end
end

function fading ()
  head ('Without normalization');
  show ('first tick with every number 0, double and single', ...
        [long_run(@double, false) ' ' long_run(@single, false)], '557 79');
  [a, power] = long_run (@double, true);
  show ('the same with normalization', [a ' ' long_run(@single, true)], 'None None');
  show ('power of ten of the sum at the end', sprintf ('%.1f', power), '-582.3');
  show ('smallest positive numbers, as powers of ten', ...
        listed ('%.1f', [-1074, -149] * log10 (2)), '-323.3 -44.9');
end

function P = survivors (T, received)
  % the message and tail bits of the path with the fewest differences, the lower state kept at a tie
  n = numel (T);
  R = rows (received);
  size1 = 4;
  table = Inf (R, size1);
  table(:, 1) = 0;
  from = zeros (R, size1, n);
  bit = zeros (R, size1, n);
  for t = 1:n
    E = T{t};
    new = Inf (R, size1);
    for r = 1:rows (E)
      total = table(:, E(r, 1)+1) + (received(:, 2*t-1) ~= E(r, 4)) + (received(:, 2*t) ~= E(r, 5));
      better = total < new(:, E(r, 2)+1);
      new(better, E(r, 2)+1) = total(better);
      from(better, E(r, 2)+1, t) = E(r, 1);
      bit(better, E(r, 2)+1, t) = E(r, 3);
    end
    table = new;
  end
  P = zeros (R, n);
  here = zeros (R, 1);
  for t = n:-1:1
    at = sub2ind (size (from), (1:R)', here + 1, t * ones (R, 1));
    P(:, t) = bit(at);
    here = from(at);
  end
end

function r = both (T, p)
  % exact shares of wrong messages and wrong bits, for the Viterbi and then the BCJR decoder
  [bits, out] = words (T);
  Y = patterns (12);
  [~, ~, S] = bcjr (T, 4, weights (T, Y, (1 - p)^2, p * (1 - p), p^2), 0.5 * ones (2, 4), 1);
  P = survivors (T, Y)(:, 1:4);
  zero = permute (S(:, 1, :), [1, 3, 2]);
  one = permute (S(:, 2, :), [1, 3, 2]);
  Q = double (one > zero * (1 + 1e-9));
  whole = zero(:, 1) + one(:, 1);
  answers = {P, Q};
  for d = 1:2
    A = answers{d};
    wrong = sum (out(A * [8; 4; 2; 1] + 1, :) ~= Y, 2);
    r(d) = sum (whole - p .^ wrong .* (1 - p) .^ (12 - wrong) / 16);
    r(d+2) = sum (sum (zero .* A + one .* (1 - A))) / 4;
  end
end

function R = records (name)
  file = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch91', [name '.txt']);
  lines = strsplit (strtrim (fileread (file)), "\n");
  R = [];
  for i = 1:numel (lines)
    if (lines{i}(1) ~= '#')
      R(end+1, :) = sscanf (lines{i}, '%f')';
    end
  end
end

function exact_rates ()
  head ('Exact error rates');
  T = shift_register (4, 5, 7, 2);
  r = both (T, 0.1);
  show ('wrong messages, Viterbi and BCJR', listed ('%.4f', r(1:2)), '0.0561 0.0652');
  show ('wrong bits, Viterbi and BCJR', listed ('%.4f', r(3:4)), '0.0234 0.0223');
  c = records ('short');
  p = 0.5 * erfc (sqrt (10 ^ (c(1) / 10) / 3));
  r = both (T, p);
  show ('flip probability of the short run', sprintf ('%.4f', p), '0.0999');
  show ('exact there, messages then bits', listed ('%.5f', r), '0.05591 0.06504 0.02331 0.02228');
  sent = c(2);
  found = [c(3) / sent, c(6) / sent, c(4) / sent / 4, c(7) / sent / 4];
  show ('simulated there, messages then bits', listed ('%.5f', found), '0.05587 0.06488 0.02329 0.02222');
  spread = [sqrt(r(1:2) .* (1 - r(1:2)) / sent), sqrt((c([5, 8]) / sent - (c([4, 7]) / sent) .^ 2) / sent) / 4];
  show ('gaps in standard deviations, messages then bits', listed ('%.1f', abs (found - r) ./ spread), '0.3 1.3 0.4 1.3');
end

function r = rates (c)
  k = 1000;
  sent = c(2);
  half = @(total, squares) 1.96 * sqrt ((squares / sent - (total / sent)^2) / sent) / k;
  r.messages = [c(3), c(6)] / sent;
  r.bits = [c(4), c(7)] / sent / k;
  r.halves = [half(c(4), c(5)), half(c(7), c(8))];
  r.less = (c(4) - c(7)) / sent / k;
  r.less_half = half (c(4) - c(7), c(11));
  r.saved = 1 - c(7) / c(4);
end

function simulated ()
  names = {'small', 'seven'};
  titles = {'Generators 5 and 7', 'Generators 171 and 133'};
  stated = {small_points(), seven_points()};
  shifts = {'0.062 0.036 0.019 0.008 0.003', '0.056 0.027 0.010'};
  smallest = {'245947 100000', '189613 34300'};
  for d = 1:2
    head (titles{d});
    R = records (names{d});
    for i = 1:rows (R)
      r = rates (R(i, :));
      show (sprintf ('%d dB, wrong bits, half widths', R(i, 1)), listed ('%.2e', [r.bits, r.halves]), stated{d}{i, 1});
      show (sprintf ('%d dB, wrong messages', R(i, 1)), listed ('%.4f', r.messages), stated{d}{i, 2});
      show (sprintf ('%d dB, fewer wrong bits and half width, then both in percent', R(i, 1)), ...
            sprintf ('%.2e %.1e %.1f %.1f', r.less, r.less_half, 100 * r.saved, 100 * r.less_half / r.bits(1)), ...
            stated{d}{i, 3});
    end
    v = R(:, 4) ./ R(:, 2);
    b = R(:, 7) ./ R(:, 2);
    slide = log (v(1:end-1) ./ b(1:end-1)) ./ log (v(1:end-1) ./ v(2:end)) .* diff (R(:, 1));
    show ('shift of the first points, dB', listed ('%.3f', slide), shifts{d});
    show ('smallest counts, wrong bits and wrong messages', ...
          sprintf ('%d %d', min (min (R(:, [4, 7]))), min (min (R(:, [3, 6])))), smallest{d});
  end
end

function s = small_points ()
  s = {'9.24e-02 8.80e-02 1.36e-04 1.22e-04', '1.0000 1.0000', '4.44e-03 5.7e-05 4.8 0.1';
       '4.20e-02 4.04e-02 9.05e-05 8.35e-05', '1.0000 1.0000', '1.59e-03 3.4e-05 3.8 0.1';
       '1.43e-02 1.39e-02 3.49e-05 3.29e-05', '0.9940 0.9955', '3.68e-04 1.2e-05 2.6 0.1';
       '3.56e-03 3.51e-03 9.86e-06 9.50e-06', '0.7870 0.7994', '5.10e-05 2.9e-06 1.4 0.1';
       '6.42e-04 6.38e-04 2.59e-06 2.54e-06', '0.2905 0.2952', '4.23e-06 6.2e-07 0.7 0.1';
       '8.22e-05 8.20e-05 4.70e-07 4.66e-07', '0.0517 0.0520', '2.61e-07 8.0e-08 0.3 0.1'};
end

function s = seven_points ()
  s = {'1.54e-01 1.43e-01 3.13e-04 2.74e-04', '1.0000 1.0000', '1.12e-02 1.3e-04 7.3 0.1';
       '4.05e-02 3.84e-02 1.65e-04 1.48e-04', '0.9762 0.9872', '2.15e-03 6.1e-05 5.3 0.1';
       '5.25e-03 5.11e-03 3.51e-05 3.30e-05', '0.4954 0.5318', '1.38e-04 1.1e-05 2.6 0.2';
       '3.84e-04 3.79e-04 4.83e-06 4.69e-06', '0.0686 0.0719', '4.65e-06 1.2e-06 1.2 0.3'};
end

function calibration ()
  head ('Computed probability against share of ones');
  R = records ('calibration');
  stated = {'0.0095 0.0095  0.0030 0.0225', '0.1441 0.1439  0.1449 0.3093', '0.2471 0.2466  0.2476 0.3790', ...
            '0.3485 0.3485  0.3488 0.4316', '0.4496 0.4498  0.4497 0.4781', '0.5504 0.5508  0.5505 0.5221', ...
            '0.6514 0.6506  0.6511 0.5683', '0.7529 0.7527  0.7524 0.6210', '0.8559 0.8562  0.8551 0.6897', ...
            '0.9905 0.9905  0.9970 0.9775'};
  for i = 1:10
    c = R(i, :);
    show (sprintf ('group %.1f to %.1f, computed and counted, true then halved', c(1) / 10, (c(1) + 1) / 10), ...
          sprintf ('%.4f %.4f  %.4f %.4f', c(4) / c(2), c(3) / c(2), c(7) / c(5), c(6) / c(5)), stated{i});
  end
  show ('fewest bits in a group, true and halved', sprintf ('%d %d', min (R(:, 2)), min (R(:, 5))), '1038657 470613');
  gap = [max(abs (R(:, 4) - R(:, 3)) ./ R(:, 2)), max(abs (R(:, 7) - R(:, 6)) ./ R(:, 5))];
  show ('largest gap, true and halved', listed ('%.4f', gap), '0.0008 0.1653');
end

function c = load_of (k, m)
  branches = (k - m + 2) * 2^(m+1) - 4;
  choices = (k - m + 1) * 2^m - 1;
  c = [2 * branches + 2 * choices, 4 * choices - 2 * k, k, choices];
end

function work ()
  head ('Work');
  held = true;
  for c = [4 3 10 9 20; 2 2 2 4 6; 5 5 5 19 121; 7 7 7 29 91]
    T = shift_register (c(1), c(3), c(4), c(2));
    [~, ~, ~, count] = bcjr (T, c(1), weights (T, zeros (1, 2 * numel (T)), 0.81, 0.09, 0.01), ...
                             0.5 * ones (2, c(1)), 1);
    held = held && isequal (count, load_of (c(1), c(2)));
  end
  show ('the run agrees with the formulas in five cases', truth (held), 'True');
  cases = {4, 2, '78 36 4 11', '28 11', '118 39 3.03';
           1000, 2, '23,982 13,980 1,000 3,995', '7,996 3,995', '38,962 11,991 3.25';
           1000, 6, '382,326 252,716 1,000 63,679', '127,484 63,679', '636,042 191,163 3.33'};
  for i = 1:3
    [k, m, ours, theirs, two] = cases{i, :};
    c = load_of (k, m);
    v = [(k - m + 2) * 2^(m+1) - 4, c(4)];
    show (sprintf ('k=%d m=%d, products, additions, divisions, kept', k, m), grouped_list (c), ours);
    show (sprintf ('k=%d m=%d, Viterbi, additions and comparisons', k, m), grouped_list (v), theirs);
    show ('operations of the two, and their ratio', ...
          sprintf ('%s %.2f', grouped_list ([sum(c(1:3)), sum(v)]), sum (c(1:3)) / sum (v)), two);
  end
  show ('kept numbers of 64 bits, and choices of one bit', grouped_list ([64 * c(4), c(4)]), '4,075,456 63,679');
end

function s = two_states (F)
  cells = cell (1, 4);
  for t = 1:4
    live = find (F(1, :, t) > 0);
    cells{t} = strjoin (arrayfun (@(i) sprintf ('%d:%d', i - 1, F(1, i, t)), live, 'UniformOutput', false), ' ');
  end
  s = strjoin (cells, ' | ');
end

function examples (T)
  head ('Examples and exercises');
  even = {[0 0 0 0 0; 0 1 1 1 1], [0 0 0 0 0; 0 1 1 1 1; 1 1 0 0 0; 1 0 1 1 1], [0 0 0 0 0; 1 0 1 1 1]};
  read = [1 0 0];
  high = [3 4 4];
  W = cell (1, 3);
  for t = 1:3
    W{t} = 1 + (high(t) - 1) * (even{t}(:, 4)' == read(t));
  end
  [F, B, S] = bcjr (even, 2, W, ones (2, 2), 1);
  show ('two states, forward', two_states (F), '0:1 | 0:1 1:3 | 0:7 1:13 | 0:41');
  show ('two states, backward', two_states (B), '0:41 | 0:17 1:8 | 0:4 1:1 | 0:1');
  show ('two states, sums for 0 and 1', sprintf ('%d %d  %d %d', S(1, :, 1), S(1, :, 2)), '17 24  28 13');
  W = weights (T, received (), 0.81, 0.09, 0.01);
  half = 0.5 * ones (2, 3);
  [~, ~, flat] = bcjr (T, 3, W, half, 1);
  leaning = half;
  leaning(:, 2) = [0.1; 0.9];
  [~, ~, S] = bcjr (T, 3, W, leaning, 1);
  show ('prior 0.9 on the second bit', listed ('%.4f', shares (S)), '0.8184 0.0920 0.8164');
  show ('ratios before and after', [listed('%.3f', ratios (flat)) '  ' listed('%.3f', ratios (S))], ...
        '-2.092 4.486 -2.080  -1.506 2.289 -1.492');
  [~, ~, S] = bcjr (T(1:3), 3, W(1:3), half, ones (1, 4));
  show ('no tail, probability of a 1', listed ('%.4f', shares (S)), '0.6311 0.3361 0.3361');
  p = shares (flat);
  show ('expected wrong bits of the block', sprintf ('%.3f', sum (min (p, 1 - p))), '0.232');
  [~, ~, S] = bcjr (T, 3, weights (T, received (), 0.64, 0.16, 0.04), half, 1);
  show ('told a flip probability of 0.2', listed ('%.4f', shares (S)), '0.7628 0.0511 0.7518');
  show ('powers of ten lost per tick, and ticks to 323.3 and 44.9 of them', ...
        sprintf ('%.3f %.0f %.0f', 582.3 / 1002, 323.3 / 582.3 * 1002, 44.9 / 582.3 * 1002), '0.581 556 77');
  show ('probability of a 1 for ratios 2 and -3', listed ('%.4f', 1 ./ (1 + exp ([2, -3]))), '0.1192 0.9526');
end

function main ()
  opening ();
  [T, S] = small_trellis ();
  theorems (T);
  splitting (S);
  fading ();
  exact_rates ();
  simulated ();
  calibration ();
  work ();
  examples (T);
  printf ('All chapter 91 numbers reproduced.\n');
end

main ();
