% Reproduce the numbers in chapter 96 of Error Correction Coding, "Serial and Product Turbo Codes".
%
%   octave --no-window-system --norc --quiet octave/ch96_serial_and_product_turbo_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch96_serial_and_product_turbo_codes.py and prints the same lines, which tools/compare-routes.sh
% checks. The simulated error rates and curves are read from the records in data/ch96/.
%
% The four-state encoder is the one of chapters 93 to 95, with feedback 1 + D + D^2 and parity 1 + D^2.
% The accumulator has the output c[t] = u[t] + c[t - 1] and starts at 0.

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
  out = strtrim (sprintf ([form ' '], values));
end

function rows = records (name)
  folder = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch96');
  rows = dlmread (fullfile (folder, [name '.txt']), ' ', 1, 0);
end

function i = j_of (sigma)
  z = (-800:800) / 80;
  x = sigma ^ 2 / 2 + sigma * z;
  gain = 1 - (max (-x, 0) + log1p (exp (-abs (x)))) / log (2);
  i = sum (exp (-z .^ 2 / 2) .* gain) / 80 / sqrt (2 * pi);
end

function s = sigma_of (information)
  low = 0;
  high = 20;
  for step = 1:60
    s = (low + high) / 2;
    if (j_of (s) < information)
      low = s;
    else
      high = s;
    end
  end
end

function out = accumulate (bits)
  out = mod (cumsum (bits, 2), 2);
end

% The encoder 1 + D, which has no feedback.
function out = plain (bits)
  out = mod (bits + [0, bits(1:end-1)], 2);
end

function out = permuted (message, q, order)
  repeated = repelem (message, 1, q);
  out = repeated(order);
end

function out = binary (n)
  out = dec2bin (0:2^n-1, n) - '0';
end

% Input bits of the four-state encoder with the two tail bits that lead back to state 0.
function out = with_tail (bits)
  a = 0;
  b = 0;
  out = bits;
  for t = 1:numel (bits) + 2
    if (t > numel (bits))
      out(t) = mod (a + b, 2);
    end
    fresh = mod (out(t) + a + b, 2);
    b = a;
    a = fresh;
  end
end

% Logarithm of the binomial coefficient, minus infinity where the coefficient is 0.
function l = lc (n, r)
  l = -Inf (size (n + r));
  n = n + zeros (size (l));
  r = r + zeros (size (l));
  good = r >= 0 & r <= n;
  l(good) = gammaln (n(good) + 1) - gammaln (r(good) + 1) - gammaln (n(good) - r(good) + 1);
end

% Inputs of length n and weight a that give the accumulator an output of weight h.
function c = words (n, a, h)
  if (a == 0)
    c = double (h == 0);
  elseif (h == 0)
    c = 0;
  else
    c = round (exp (lc (n - h, floor (a / 2)) + lc (h - 1, floor ((a + 1) / 2) - 1)));
  end
end

% Mean number of code words of weight h from messages of weight j, over all permutations.
function m = expected (k, q, j, h)
  if (j == 0 || h == 0)
    m = double (j == 0 && h == 0);
  else
    m = exp (lc (k, j) + lc (q * k - h, floor (q * j / 2)) + lc (h - 1, floor ((q * j + 1) / 2) - 1) - lc (q * k, q * j));
  end
end

function total = light (k, q, j, top)
  total = 0;
  for h = 1:top
    total += expected (k, q, j, h);
  end
end

% The union bound on the block error probability, averaged over all permutations.
function total = union_bound (k, q, db)
  n = q * k;
  j = 1:k;
  low = floor (q * j / 2);
  high = floor ((q * j + 1) / 2);
  choice = lc (k, j) - lc (n, q * j);
  total = 0;
  for h = 1:n
    ways = sum (exp (choice + lc (n - h, low) + lc (h - 1, high - 1)));
    total += ways * erfc (sqrt (2 * h * 10 ^ (db / 10) / q) / sqrt (2)) / 2;
  end
end

% One run as rows of iteration, bit error rate, its standard error, block error rate and wrong blocks.
function out = errors (name, label)
  rows = records (name);
  m = numel (label);
  rows = rows(all (rows(:, 1:m) == label, 2), :);
  places = 1000;
  if (strcmp (name, 'product'))
    places = 121;
  elseif (strcmp (name, 'repeat'))
    places = label(2);
  end
  count = rows(:, m + 5);
  average = rows(:, m + 2) ./ count;
  spread = sqrt ((rows(:, m + 4) ./ count - average .^ 2) ./ count);
  out = [rows(:, m + 1), average / places, spread / places, rows(:, m + 3) ./ count, rows(:, m + 3)];
end

% One column of the records at one iteration, for several runs, one run in each row of labels.
function out = rates (name, labels, step, form, column)
  values = zeros (1, rows (labels));
  for i = 1:rows (labels)
    run = errors (name, labels(i, :));
    values(i) = run(run(:, 1) == step, column);
  end
  out = listed (values, form);
end

% Prior information and score at the measured points of one curve.
function points = curve (kind)
  rows = records ('curves');
  rows = rows(rows(:, 1) == kind, :);
  points = [arrayfun(@j_of, rows(:, 3)), rows(:, 4)];
end

function y = repetition (x)
  y = j_of (sqrt (2) * sigma_of (x));
end

% Decision and extrinsic values of the list decoder for one row, with one listed word in each row of members.
function [best, out] = soft_word (values, members, beta)
  scores = (1 - 2 * members) * values';
  [top, place] = max (scores);
  best = members(place, :);
  out = zeros (size (values));
  for i = 1:numel (values)
    rival = scores(members(:, i) != best(i));
    s = 1 - 2 * best(i);
    if (isempty (rival))
      out(i) = beta * s;
    else
      out(i) = s * (top - max (rival)) / 2 - values(i);
    end
  end
end

% Sign product times the smallest size of the other values, for every place.
function out = smallest (values)
  out = zeros (size (values));
  for i = 1:numel (values)
    rest = values([1:i-1, i+1:end]);
    out(i) = prod (sign (rest)) * min (abs (rest));
  end
end

% The noiseless samples in units of 1/sqrt(2), with a known +1 before the first symbol.
function out = two_taps (bits)
  symbols = 1 - 2 * [0, bits];
  out = symbols(2:end) + symbols(1:end-1);
end

% Whether the formula counts the inputs of length n right, for every pair of weights.
function right = counted (n)
  inputs = binary (n);
  found = accumarray ([sum(inputs, 2), sum(accumulate (inputs), 2)] + 1, 1, [n + 1, n + 1]);
  right = true;
  for a = 0:n
    for h = 0:n
      right = right && found(a + 1, h + 1) == words (n, a, h);
    end
  end
end

% Whether the mean over every permutation of the qk places agrees, for every pair of weights.
function right = averaged (k, q)
  n = q * k;
  orders = perms (1:n);
  messages = binary (k);
  right = true;
  found = zeros (k + 1, n + 1);
  for i = 1:rows (messages)
    repeated = repelem (messages(i, :), 1, q);
    weights = sum (accumulate (reshape (repeated(orders), size (orders))), 2);
    j = sum (messages(i, :)) + 1;
    found(j, :) += accumarray (weights + 1, 1, [n + 1, 1])';
  end
  for j = 0:k
    for h = 0:n
      right = right && abs (found(j + 1, h + 1) / rows (orders) - expected (k, q, j, h)) < 1e-9;
    end
  end
end

% Largest weight that 1 + D gives to a message with a single 1, over every permutation.
function top = heaviest (k, q)
  orders = perms (1:q * k);
  singles = eye (k);
  top = 0;
  for i = 1:k
    for t = 1:rows (orders)
      top = max (top, sum (plain (permuted (singles(i, :), q, orders(t, :)))));
    end
  end
end

function main ()
  order = [0 3 6 1 4 7 2 5 8] + 1;

  head ('One encoder behind the other');
  show ('permuted bits of 1 0 1', listed (permuted ([1 0 1], 3, order), '%d'), '1 0 1 1 0 1 1 0 1');
  show ('sent word', listed (accumulate (permuted ([1 0 1], 3, order)), '%d'), '1 1 0 1 1 0 1 1 0');
  show ('word of 1 0 0', listed (accumulate (permuted ([1 0 0], 3, order)), '%d'), '1 1 1 0 0 0 1 1 1');
  show ('word of 1 0 0 without the permutation', listed (accumulate (permuted ([1 0 0], 3, 1:9)), '%d'), '1 0 1 1 1 1 1 1 1');
  messages = binary (3);
  weights = zeros (1, 8);
  for i = 1:8
    weights(i) = sum (accumulate (permuted (messages(i, :), 3, order)));
  end
  show ('weights of the eight words', listed (weights, '%d'), '0 4 5 3 6 6 3 5');
  k = [100 1000];
  show ('encoder steps with the tail', listed ([numel(with_tail (zeros (1, 100))), numel(with_tail (zeros (1, 1000)))], '%d'), '102 1002');
  show ('bits sent', listed (3 * k + 10, '%d'), '310 3010');
  show ('rates', listed (k ./ (3 * k + 10), '%.4f'), '0.3226 0.3322');

  head ('What the interleaver gains');
  show ('lengths up to 12 whose counts are right', sprintf ('%d', sum (arrayfun (@counted, 1:12))), '12');
  few = arrayfun (@(h) words (9, 3, h), 1:9);
  show ('three ones in nine places, output weights 1 to 9', listed (few, '%d'), '0 7 12 15 16 15 12 7 0');
  show ('their sum', sprintf ('%d', sum (few)), '84');
  show ('codes of six places whose means are right', sprintf ('%d', averaged (2, 3) + averaged (3, 2)), '2');
  show ('words of weight 2 from one message bit', listed ([expected(100, 3, 1, 2), expected(1000, 3, 1, 2)], '%.6f'), '0.006689 0.000667');
  show ('their ratio', sprintf ('%.2f', expected (100, 3, 1, 2) / expected (1000, 3, 1, 2)), '10.03');
  cases = [2 1; 2 2; 3 1; 3 2; 3 3; 3 4; 4 1; 4 2];
  stated = {'9.7739 9.9775', '63.5909 67.1065', '0.2956 0.0300', '2.5275 0.2653', '0.2476 0.0026', '0.7362 0.0079', '0.3293 0.0337', '0.0659 0.0007'};
  for i = 1:8
    q = cases(i, 1);
    j = cases(i, 2);
    show (sprintf ('words up to weight 10, %d copies, message weight %d', q, j), listed ([light(100, q, j, 10), light(1000, q, j, 10)], '%.4f'), stated{i});
  end
  show ('ratios for five copies', listed ([light(100, 5, 1, 10) / light(1000, 5, 1, 10), light(100, 5, 2, 10) / light(1000, 5, 2, 10)], '%.1f'), '98.6 971.2');
  show ('heaviest word of a single 1 without feedback', listed ([heaviest(2, 3), heaviest(3, 2)], '%d'), '6 4');
  sizes = [1 100 3; 1 200 3; 1 400 3; 1 800 3];
  show ('measured block error rates at 3 dB', rates ('repeat', sizes, 30, '%.2e', 4), '1.35e-02 5.06e-03 2.24e-03 9.86e-04');
  bound = arrayfun (@(k) union_bound (k, 3, 3), [100 200 400 800]);
  show ('union bounds at 3 dB', listed (bound, '%.2e'), '5.43e-03 2.48e-03 1.20e-03 5.89e-04');
  first = errors ('repeat', [1 100 3]);
  last = errors ('repeat', [1 800 3]);
  show ('falls from 100 to 800', listed ([first(end, 4) / last(end, 4), bound(1) / bound(end)], '%.1f'), '13.7 9.2');

  head ('What the two decoders exchange');
  show ('repetition curve', listed (arrayfun (@repetition, [0.1 0.3 0.5 0.7 0.9]), '%.3f'), '0.187 0.499 0.736 0.900 0.988');
  loop = curve (0);
  open = curve (1);
  inner = curve (2);
  show ('inner starts, accumulator, 1 + D, serial', listed ([loop(1, 2), open(1, 2), inner(1, 2)], '%.4f'), '0.1994 0.0002 0.4549');
  show ('inner ends, accumulator, 1 + D, serial', listed ([loop(end, 2), open(end, 2), inner(end, 2)], '%.4f'), '0.9996 0.6632 0.9996');
  show ('end of 1 + D', sprintf ('%.4f', j_of (2 * sqrt (2) / sqrt (1.5 / 10 ^ 0.1))), '0.6620');
  show ('one channel value of the serial code', sprintf ('%.4f', j_of (2 / sqrt (3.01 / 2 / 10 ^ 0.1))), '0.4297');
  gaps = arrayfun (@repetition, loop(:, 2)) - loop(:, 1);
  show ('round trips of the accumulator ahead', sprintf ('%d', sum (gaps > 0)), '12');
  show ('smallest lead below 0.95', sprintf ('%.3f', min (gaps(loop(:, 1) < 0.95))), '0.032');
  behind = open(open(:, 1) > 0.5 & arrayfun (@repetition, open(:, 2)) < open(:, 1), 1);
  show ('first point where 1 + D falls behind', sprintf ('%.3f', behind(1)), '0.851');
  outer = curve (3);
  show ('outer curve', listed (outer(4:7, 2), '%.4f'), '0.1010 0.4636 0.8330 0.9695');
  show ('at the inputs', listed (outer(4:7, 1), '%.3f'), '0.319 0.486 0.637 0.760');

  head ('Repeat-accumulate codes');
  places = [1 1000 0.5; 1 1000 1; 1 1000 1.5; 1 1000 2];
  show ('block error rate, iteration 10', rates ('repeat', places, 10, '%.4f', 4), '0.9951 0.8063 0.2338 0.0213');
  show ('block error rate, iteration 30', rates ('repeat', places, 30, '%.4f', 4), '0.7247 0.1314 0.0097 0.0025');
  show ('bit error rate, iteration 30', rates ('repeat', places, 30, '%.2e', 2), '4.73e-02 4.94e-03 1.12e-04 5.79e-05');
  show ('wrong blocks, iteration 30', rates ('repeat', places, 30, '%d', 5), '10146 1839 136 70');
  places = [0 1000 1; 0 1000 2; 0 1000 3];
  show ('bit error rate without feedback', rates ('repeat', places, 30, '%.3f', 2), '0.235 0.221 0.194');
  show ('its first iteration', rates ('repeat', places, 1, '%.3f', 2), '0.499 0.498 0.499');
  show ('bit error rate at 2 dB, iteration 25', rates ('repeat', [1 1000 2], 25, '%.2e', 2), '1.42e-05');
  show ('wrong blocks at 2 dB, iteration 25', rates ('repeat', [1 1000 2], 25, '%d', 5), '82');
  ends = records ('endings');
  left = ends(ends(:, 1) == 1, 3);
  show ('wrong blocks and wrong bits at 2 dB', listed ([numel(left), sum(left)], '%d'), '70 1620');
  show ('those with more than 50 wrong bits', listed ([sum(left > 50), sum(left(left > 50))], '%d'), '13 1394');
  likelier = left(ends(ends(:, 1) == 1, 4) == 1);
  show ('those whose decided word is likelier, their bits, the most in one', listed ([numel(likelier), sum(likelier), max(likelier)], '%d'), '29 50 2');
  open = ends(ends(:, 1) == 0, 3);
  near = open(open < 500);
  far = 1000 - open(open >= 500);
  show ('1 + D at 1 dB, blocks near the message and near its complement', listed ([numel(near), numel(far)], '%d'), '1085 315');
  show ('average distance', listed ([mean(near), mean(far)], '%.1f'), '18.0 18.5');
  show ('largest distance', listed ([max(near), max(far)], '%d'), '41 37');
  show ('words of 1 1 1 without feedback', listed (plain (permuted ([1 1 1], 3, order)), '%d'), '1 0 0 0 0 0 0 0 0');
  show ('least block error rate without feedback at 2 dB', sprintf ('%.3f', erfc (sqrt (10 ^ 0.2 / 3)) / 2), '0.152');

  head ('Serial against parallel');
  blocks = {'4.32e-01 1.11e-01 1.59e-02 1.09e-03 8.21e-05', '2.34e-01 7.95e-02 2.80e-02 1.36e-02 8.02e-03'};
  bits = {'4.64e-02 9.66e-03 1.24e-03 7.34e-05 4.52e-06', '6.36e-03 1.10e-03 2.02e-04 5.43e-05 2.42e-05'};
  wrong = {'3025 1555 892 304 69', '1641 1113 1569 759 449'};
  for code = 0:1
    places = [code * ones(5, 1), [0.5; 0.75; 1; 1.25; 1.5]];
    show (sprintf ('block error rates, code %d', code), rates ('concatenated', places, 10, '%.2e', 4), blocks{code + 1});
    show (sprintf ('bit error rates, code %d', code), rates ('concatenated', places, 10, '%.2e', 2), bits{code + 1});
    show (sprintf ('wrong blocks, code %d', code), rates ('concatenated', places, 10, '%d', 5), wrong{code + 1});
  end
  show ('trellis steps in ten iterations', listed ([10 * (1002 + 2006), 10 * 2 * 1002], '%d'), '30080 20040');
  places = [0 1; 0 1.25; 0 1.5];
  show ('trellis steps in seven serial iterations', sprintf ('%d', 7 * (1002 + 2006)), '21056');
  show ('serial block error rates, iteration 7', rates ('concatenated', places, 7, '%.2e', 4), '4.22e-02 3.61e-03 1.90e-04');
  show ('their wrong blocks', rates ('concatenated', places, 7, '%d', 5), '2362 1012 160');

  head ('Turbo product codes');
  even = messages(mod (sum (messages, 2), 2) == 0, :);
  row = [0.9 0.2 -0.3];
  [best, back] = soft_word (row, even, 0.5);
  show ('best word', listed (best, '%d'), '0 1 1');
  show ('extrinsic values', listed (back, '%.1f'), '-0.2 -0.3 0.2');
  show ('smallest other value', listed (smallest (row), '%.1f'), '-0.2 -0.3 0.2');
  [~, back] = soft_word (row, [0 0 0; 0 1 1], 0.5);
  show ('two words on the list', listed (back, '%.1f'), '0.5 -0.3 0.2');
  show ('rate', sprintf ('%.3f', 121 / 256), '0.473');
  stated = {'9.41e-01 8.50e-01 6.95e-01 4.97e-01', '4.02e-02 8.00e-03 1.42e-03 2.11e-04', '1.40e-01 3.18e-02 4.32e-03 3.92e-04'};
  for kind = 0:2
    places = [kind * ones(4, 1), [2; 2.5; 3; 3.5]];
    show (sprintf ('block error rates, decoder %d', kind), rates ('product', places, 4, '%.2e', 4), stated{kind + 1});
  end
  show ('wrong blocks at 3.5 dB', rates ('product', [1 3.5; 2 3.5], 4, '%d', 5), '177 329');

  head ('Turbo equalization');
  show ('samples of 0 1 1', listed (two_taps ([0 1 1]), '%d'), '2 0 -2');
  show ('samples of 0 0 1', listed (two_taps ([0 0 1]), '%d'), '2 2 0');
  places = [0 3; 0 4; 0 5; 0 6];
  still = [2 3; 2 4; 2 5; 2 6];
  show ('two taps, iteration 1', rates ('channel', places, 1, '%.3f', 4), '1.000 0.973 0.629 0.166');
  show ('two taps, iteration 10', rates ('channel', places, 10, '%.3f', 4), '0.816 0.304 0.053 0.006');
  show ('wrong blocks', rates ('channel', places, 10, '%d', 5), '11423 8506 1475 355');
  show ('no memory', rates ('channel', still, 1, '%.3f', 4), '0.793 0.293 0.053 0.006');
  show ('its wrong blocks', rates ('channel', still, 1, '%d', 5), '11101 8202 1477 344');
  show ('precoder, wrong blocks', rates ('channel', [1 2.5; 1 3; 1 3.5; 1 4], 10, '%d', 5), '185 5 2 2');
  taps = curve (4);
  coded = curve (5);
  show ('curve without precoder, start and end', listed ([taps(1, 2), taps(end, 2)], '%.4f'), '0.6665 0.7935');
  show ('curve with precoder, start and end', listed ([coded(1, 2), coded(end, 2)], '%.4f'), '0.5783 0.9996');
  show ('no memory at 4 dB', sprintf ('%.4f', j_of (2 / sqrt (1.002 / 10 ^ 0.4))), '0.7937');

  head ('Worked examples and exercises');
  copies = [1.2 -0.4 0.7];
  show ('repetition returns', listed (sum (copies) - copies, '%.1f'), '0.3 1.9 0.8');
  root = sqrt (2);
  near = exp (-(1 - root) ^ 2);
  far = exp (-(1 + root) ^ 2);
  show ('two-tap values', listed ([2 * root - 2, 2 * root + 2, log((near + exp (-1)) / (exp (-1) + far))], '%.3f'), '0.828 4.828 1.183');
  show ('word of 1 1 0', listed (accumulate (permuted ([1 1 0], 3, order)), '%d'), '1 0 0 1 0 0 1 0 0');
  show ('four ones giving weight 2', sprintf ('%d of %d', words (9, 4, 2), nchoosek (9, 4)), '21 of 126');
  copies = [0.5 -1.1 0.3 0.9];
  show ('four copies', listed (sum (copies) - copies, '%.1f'), '0.1 1.7 0.3 -0.3');
  [best, back] = soft_word ([-0.6 0.1 0.4], even, 0.5);
  show ('list decoding', [listed(best, '%d') ' with ' listed(back, '%.1f')], '1 1 0 with 0.1 -0.4 -0.1');
  show ('samples of 1 0 1', listed (two_taps ([1 0 1]), '%d'), '0 0 0');

  printf ('All chapter 96 numbers reproduced.\n');
end

main ();
