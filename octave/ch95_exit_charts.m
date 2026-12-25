% Reproduce the numbers in chapter 95 of Error Correction Coding, "EXIT Charts".
%
%   octave --no-window-system --norc --quiet octave/ch95_exit_charts.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch95_exit_charts.py and prints the same lines, which tools/compare-routes.sh checks. The
% simulated information values are read from the records in data/ch95/.
%
% The encoder is the one of chapters 93 and 94, with feedback 1 + D + D^2 and parity 1 + D^2. An
% information value is in bits for each message bit unless a name says otherwise.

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
  folder = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch95');
  rows = dlmread (fullfile (folder, [name '.txt']), ' ', 1, 0);
end

function r = rate_of (k)
  r = k / (3 * k + 8);
end

function v = variance_of (k, db)
  v = 1 / (2 * rate_of (k) * 10 ^ (db / 10));
end

function g = gain (x)
  g = 1 - (max (-x, 0) + log1p (exp (-abs (x)))) / log (2);
end

function i = gaussian (mean_of, variance, scale)
  z = (-800:800) / 80;
  i = sum (exp (-z .^ 2 / 2) .* gain (scale * (mean_of + sqrt (variance) * z))) / 80 / sqrt (2 * pi);
end

function i = j_of (sigma)
  i = gaussian (sigma ^ 2 / 2, sigma ^ 2, 1);
end

function x = bisect (low, high, below)
  for step = 1:60
    middle = (low + high) / 2;
    if (below (middle))
      low = middle;
    else
      high = middle;
    end
  end
  x = (low + high) / 2;
end

function s = sigma_of (information)
  s = bisect (0, 20, @(sigma) j_of (sigma) < information);
end

function db = limit (rate)
  db = bisect (-5, 10, @(x) j_of (2 * sqrt (2 * rate * 10 ^ (x / 10))) < rate);
end

% The curve at the prior informations 0, 0.02, ..., 1, each measured point shifted by some standard errors.
function values = curve (point, errors)
  rows = records ('curves');
  rows = rows(rows(:, 1) == point, :);
  values = [rows(:, 4)' + errors * rows(:, 5)', ends(65536, point / 100)];
end

function out = staircase (values)
  out = zeros (1, 40);
  x = 0;
  for h = 1:40
    i = min (floor (x * 50), 49);
    x = values(i + 1) + (x * 50 - i) * (values(i + 2) - values(i + 1));
    out(h) = x;
  end
end

function x = meeting (values)
  gaps = values(1:50) - (0:49) / 50;
  i = find (gaps(1:49) >= 0 & gaps(2:50) < 0, 1);
  x = (i - 1 + gaps(i) / (gaps(i) - gaps(i + 1))) / 50;
end

function w = ones_after (r)
  w = 2 * floor (r / 3) + 4 + (mod (r, 3) > 0);
end

function i = ends (k, db)
  sigma = sqrt (variance_of (k, db));
  total = 0;
  for r = 0:k - 1
    w = ones_after (r);
    if (w > 400)
      total = total + k - r;
      break;
    end
    total = total + j_of (2 * sqrt (w) / sigma);
  end
  i = total / k;
end

function i = constant_end (count, k, db)
  i = j_of (2 * sqrt (count / variance_of (k, db)));
end

% Parity bits and tail inputs, one message in each row.
function [parity, tail] = encode (bits)
  [count, k] = size (bits);
  a = zeros (count, 1);
  b = a;
  parity = zeros (count, k + 2);
  tail = zeros (count, 2);
  for t = 1:k + 2
    if (t <= k)
      u = bits(:, t);
    else
      u = mod (a + b, 2);
      tail(:, t - k) = u;
    end
    w = mod (u + a + b, 2);
    parity(:, t) = mod (w + b, 2);
    b = a;
    a = w;
  end
end

function parity = feedforward (bits)
  count = rows (bits);
  u = [zeros(count, 2), bits, zeros(count, 2)];
  parity = mod (u(:, 3:end) + u(:, 2:end - 1) + u(:, 1:end - 2), 2);
end

function x = threshold (run)
  r = records ('search');
  r = r(r(:, 1) == run, :);
  i = find (r(1:end - 1, 4) <= 0 & r(2:end, 4) > 0, 1);
  x = (r(i, 2) + (r(i + 1, 2) - r(i, 2)) * -r(i, 4) / (r(i + 1, 4) - r(i, 4))) / 100;
end

function r = loop (k, point)
  r = records ('loop');
  r = r(r(:, 1) == k & r(:, 2) == point, :);
end

function r = pool (point)
  r = records ('pool');
  r = r(r(:, 1) == point, 4)';
end

function i = information (counts)
  back = flipud (counts);
  used = counts > 0;
  i = sum (counts(used) / sum (counts) .* log2 (2 * counts(used) ./ (counts(used) + back(used))));
end

function r = log_ratio (counts, b)
  r = log (counts(121 + b) ./ counts(120 - b))';
end

% Patterns of e erasures among the other places that leave a bit open, summed over the places.
function counts = undetermined (words, n)
  counts = zeros (1, n);
  patterns = 0:2 ^ n - 1;
  sizes = sum (dec2bin (patterns, n) == '1', 2)';
  for i = 0:n - 1
    rest = words(bitand (words, 2 ^ i) > 0) - 2 ^ i;
    open = false (size (patterns));
    for w = rest(:)'
      open = open | bitand (w, patterns) == w;
    end
    open = open & bitand (patterns, 2 ^ i) == 0;
    for e = 0:n - 1
      counts(e + 1) = counts(e + 1) + sum (open & sizes == e);
    end
  end
end

function a = area (counts, n)
  e = 0:n - 1;
  a = sum (counts .* factorial (e) .* factorial (n - 1 - e)) / factorial (n) / n;
end

function out = truth (value)
  names = {'False', 'True'};
  out = names{value + 1};
end

function main ()
  halves = [1 2 3 4 6 8 13 20 40];
  points = [-20 30];

  head ('Four values');
  values = [log(15), -log(7), -log(3), -log(3)];
  gains = gain (values .* [1, -1, 1, -1]);
  show ('LLRs', listed (values, '%.2f'), '2.71 -1.95 -1.10 -1.10');
  show ('contributions', listed (gains, '%.3f'), '0.907 0.807 -1.000 0.585');
  show ('average', sprintf ('%.3f', sum (gains) / 4), '0.325');

  head ('The Gaussian model');
  show ('J at 1, 2, 3, 4', listed (arrayfun (@j_of, 1:4), '%.4f'), '0.1607 0.4859 0.7600 0.9128');
  show ('sigma for information 0.25, 0.5, 0.75, 0.98', listed (arrayfun (@sigma_of, [0.25, 0.5, 0.75, 0.98]), '%.3f'), '1.291 2.044 2.954 5.155');
  show ('mean and variance at information 0.5', sprintf ('%.3f %.3f', sigma_of (0.5) ^ 2 / 2, sigma_of (0.5) ^ 2), '2.088 4.176');
  show ('noise variances at -0.2 and 0.3 dB', listed ([variance_of(65536, -0.2), variance_of(65536, 0.3)], '%.4f'), '1.5708 1.3999');
  show ('information of one channel value at -0.2 and 0.3 dB', listed ([constant_end(1, 65536, -0.2), constant_end(1, 65536, 0.3)], '%.4f'), '0.3513 0.3831');
  show ('change of Eb/N0 between 65536 and 1024 bits for the same noise', sprintf ('%.3f dB', 10 * log10 (rate_of (65536) / rate_of (1024))), '0.011 dB');

  head ('The histogram');
  counts = records ('histogram');
  averages = records ('averages');
  names = {'log-MAP', 'max-log-MAP'};
  stated = {'0.5431', '0.5427', '1.128 3.129 5.088', '0.999'; '0.5187', '0.5305', '0.815 2.437 4.186', '0.806'};
  for m = 1:2
    c = counts(:, 1 + m);
    x = ((0:23) + 0.5) / 4;
    show ([names{m} ': values'], sprintf ('%d', sum (c)), '13107200');
    show ([names{m} ': average of the formula'], sprintf ('%.4f', averages(m, 5)), stated{m, 1});
    show ([names{m} ': information of the histogram'], sprintf ('%.4f', information (c)), stated{m, 2});
    show ([names{m} ': log ratio near 1.125, 3.125 and 5.125'], listed (log_ratio (c, [4 12 20]), '%.3f'), stated{m, 3});
    show ([names{m} ': slope up to 6'], sprintf ('%.3f', sum (x .* log_ratio (c, 0:23)) / sum (x .^ 2)), stated{m, 4});
  end

  head ('The transfer curve');
  rows_of = records ('curves');
  stated = {'0.1405 0.2403 0.3819 0.5680 0.7897', '-0.0327 0.56'; '0.1977 0.3103 0.4583 0.6376 0.8330', '0.0077 0.98'};
  for p = 1:2
    values = curve (points(p), 0);
    name = sprintf ('%.1f dB', points(p) / 100);
    show ([name ', priors 0, 0.2, 0.4, 0.6, 0.8'], listed (values([1 11 21 31 41]), '%.4f'), stated{p, 1});
    [least, i] = min (values(1:50) - (0:49) / 50);
    show ([name ', smallest gap and its prior'], sprintf ('%.4f %.2f', least, (i - 1) / 50), stated{p, 2});
    show ([name ', largest standard error'], sprintf ('%.4f', max (rows_of(rows_of(:, 1) == points(p), 5))), '0.0006');
    show ([name ', points that do not rise'], sprintf ('%d', sum (diff (values) <= 0)), '0');
  end
  values = curve (30, 0);
  show ('gap at 0.6 for 0.3 dB', sprintf ('%.4f', values(31) - 0.6), '0.0376');
  stall = meeting (curve (-20, 0));
  show ('first crossing at -0.2 dB', sprintf ('%.3f', stall), '0.320');

  head ('The threshold');
  runs = sort (arrayfun (@threshold, 1:10));
  spread = std (runs);
  r = records ('search');
  show ('all runs together', sprintf ('%.3f dB', threshold (0)), '0.034 dB');
  show ('ten runs', listed (runs, '%.3f'), '0.007 0.027 0.031 0.031 0.034 0.035 0.037 0.039 0.046 0.052');
  show ('standard deviation of a run and of the mean', sprintf ('%.3f %.3f', spread, spread / sqrt (10)), '0.012 0.004');
  show ('smallest gap at 0.03 and 0.04 dB', listed (r(r(:, 1) == 0 & (r(:, 2) == 3 | r(:, 2) == 4), 4), '%.5f'), '-0.00056 0.00084');
  show ('capacity limit for this rate', sprintf ('%.2f dB', limit (rate_of (65536))), '-0.50 dB');
  show ('threshold less limit', sprintf ('%.2f dB', threshold (0) - limit (rate_of (65536))), '0.53 dB');

  head ('The staircase and the decoder');
  names = {'staircase', 'decoder, 65536 bits', 'independent priors', 'decoder, 1024 bits'};
  stated = {'0.141 0.207 0.244 0.268 0.294 0.306 0.317 0.319 0.320', '0.198 0.309 0.387 0.447 0.543 0.622 0.798 0.974 1.000';
            '0.140 0.206 0.244 0.268 0.295 0.308 0.320 0.323 0.324', '0.197 0.309 0.388 0.450 0.548 0.631 0.812 0.972 1.000';
            '0.140 0.207 0.245 0.268 0.295 0.307 0.318 0.321 0.322', '0.198 0.307 0.387 0.448 0.548 0.631 0.812 0.978 1.000';
            '0.141 0.207 0.247 0.272 0.303 0.322 0.350 0.371 0.390', '0.198 0.310 0.390 0.453 0.552 0.629 0.746 0.807 0.844'};
  wrong = {'400 18400', '15 7138'};
  for p = 1:2
    name = sprintf ('%.1f dB', points(p) / 100);
    long = loop (65536, points(p));
    short = loop (1024, points(p));
    lines = [staircase(curve (points(p), 0)); long(:, 5)'; pool(points(p)); short(:, 5)'];
    for i = 1:4
      show ([name ', ' names{i}], listed (lines(i, halves), '%.3f'), stated{i, p});
    end
    show ([name ', wrong blocks of 65536 and 1024 bits'], sprintf ('%d %d', long(40, 10), short(40, 10)), wrong{p});
    show ([name ', blocks'], sprintf ('%d %d', long(40, 4), short(40, 4)), '400 20000');
  end
  show ('half iterations to 0.99: staircase, decoder, independent priors', listed ([find(lines(1, :) > 0.99, 1), find(lines(2, :) > 0.99, 1), find(lines(3, :) > 0.99, 1)], '%d'), '23 23 22');
  low = staircase (curve (30, -1));
  high = staircase (curve (30, 1));
  show ('staircase at half iteration 13, curve one standard error lower and higher', listed ([low(13), high(13)], '%.3f'), '0.793 0.803');
  show ('standard error of the decoder at half iteration 13 and 20', listed (long([13 20], 6), '%.4f'), '0.0021 0.0011');
  [most, h] = max (abs (lines(2, :) - lines(1, :)));
  show ('largest distance from the staircase and its half iteration', sprintf ('%.2g %d', most, h), '0.013 13');
  [most, h] = max (abs (lines(2, :) - lines(3, :)));
  show ('largest distance from independent priors and its half iteration', sprintf ('%.2g %d', most, h), '0.0071 18');
  h = [1 4 8];
  show ('variance over twice the mean at half iterations 1, 4, 8', listed ((long(h, 8) - long(h, 7) .^ 2) ./ (2 * long(h, 7)), '%.2f'), '1.20 1.25 1.19');
  show ('standard deviation between blocks at half iteration 10, 1024 and 65536 bits', listed ([short(10, 6) * sqrt(20000), long(10, 6) * sqrt(400)], '%.2f'), '0.21 0.03');

  head ('The error rate at the stall');
  power = sigma_of (stall) ^ 2;
  channel = 4 / variance_of (65536, -0.2);
  long = loop (65536, -20);
  show ('variances: extrinsic, channel, sum', listed ([power, channel, 2 * power + channel], '%.3f'), '2.254 2.547 7.054');
  show ('predicted error rate', sprintf ('%.3f', erfc (sqrt (2 * power + channel) / 2 / sqrt (2)) / 2), '0.092');
  show ('measured error rate', sprintf ('%.3f', long(40, 9) / 400 / 65536), '0.091');

  head ('The end point');
  recursive = true;
  plain = true;
  for k = 1:40
    [parity, tail] = encode (eye (k));
    recursive = recursive && isequal (sum (parity, 2) + sum (tail, 2), ones_after ((k - 1:-1:0)'));
    plain = plain && all (sum (feedforward (eye (k)), 2) == 3);
  end
  show ('ones for a single 1, blocks of 1 to 40 bits', truth (recursive), 'True');
  show ('feedforward: three ones, blocks of 1 to 40 bits', truth (plain), 'True');
  names = {'recursive', 'feedforward'};
  stated = {'0.98774 0.98791 0.5', '0.99930 0.99929 -0.5', '0.99999 0.99999 -0.4', '0.73083 0.73159 0.8', '0.74339 0.74370 0.6', '0.74422 0.74408 -0.3'};
  r = records ('ends');
  for i = 1:6
    if (r(i, 1) == 1)
      exact = constant_end (3, r(i, 2), 0.3);
    else
      exact = ends (r(i, 2), 0.3);
    end
    show (sprintf ('%s, %d bits: formula, simulation, distance in standard errors', names{r(i, 1) + 1}, r(i, 2)), sprintf ('%.5f %.5f %.1f', exact, r(i, 5), (r(i, 5) - exact) / r(i, 6)), stated{i});
  end
  show ('missing bits of information per block of 64, 1024 and 65536 bits', listed (arrayfun (@(k) k * (1 - ends (k, 0.3)), [64 1024 65536]), '%.2f'), '0.78 0.71 0.71');

  head ('The area on the erasure channel');
  bits = mod (floor ((0:15)' ./ [1 2 4 8]), 2);
  [parity, tail] = encode (bits);
  words = ([bits, tail, parity] * (2 .^ (0:11))')';
  counts = undetermined (words, 12);
  show ('sent bits and code words', sprintf ('%d %d', 12, numel (words)), '12 16');
  show ('open cases for 0 to 11 erasures', listed (counts, '%d'), '0 0 0 0 20 170 628 1258 1344 584 128 12');
  show ('area', sprintf ('%.10f', area (counts, 12)), '0.3333333333');

  head ('The exercises');
  gains = gain ([log(3), log(7), 0, -log(3)]);
  show ('contributions and average', listed ([gains, sum(gains) / 4], '%.3f'), '0.585 0.807 0.000 -1.000 0.098');
  show ('average for values times 0.5, 1 and 2', listed ([gaussian(1, 2, 0.5), gaussian(1, 2, 1), gaussian(1, 2, 2)], '%.3f'), '0.235 0.290 0.180');
  steps = zeros (1, 4);
  x = 0;
  for i = 1:4
    x = 0.2 + 0.6 * x;
    steps(i) = x;
  end
  show ('four half iterations of 0.2 + 0.6 x', listed (steps, '%.4f'), '0.2000 0.3200 0.3920 0.4352');
  show ('threshold from the two gaps', sprintf ('%.3f', 0.03 + 0.01 * 0.00056 / (0.00056 + 0.00084)), '0.034');
  show ('end point for the parity 1 + D^2 without feedback', sprintf ('%.3f', constant_end (2, 65536, 0.3)), '0.606');
  show ('areas of the repetition and the parity-check code of length 3', listed ([area(undetermined ([0 7], 3), 3), area(undetermined ([0 3 5 6], 3), 3)], '%.4f'), '0.3333 0.6667');

  printf ('All chapter 95 numbers reproduced.\n');
end

main ();
