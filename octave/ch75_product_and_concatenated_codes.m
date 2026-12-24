% Reproduce the numbers in chapter 75 of Error Correction Coding,
% "Product and Concatenated Codes", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch75_product_and_concatenated_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch75_product_and_concatenated_codes.py and prints the same
% lines, which tools/compare-routes.sh checks. The simulated counts are read from
% data/ch75/simulation.txt, as in the Python script.
%
% A row or a column of a product array is an integer whose bit i is place i. Many
% arrays are decoded together, one array to a row of a matrix.

1;

function show (label, value, stated)
  if (islogical (value))
    names = {'False', 'True'};
    value = names{value + 1};
  elseif (isnumeric (value))
    value = sprintf ('%d', value);
  end
  if (! strcmp (value, stated))
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
  printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
end

function head (title)
  printf ('== %s\n', title);
end

function s = bits (w)
  s = sprintf ('%d', w);
end

function s = list (v)
  s = strtrim (sprintf ('%d ', v));
end

function s = half_up (x, digits)
  scale = 10 ^ digits;
  whole = floor (x * scale + 0.5);
  s = sprintf (sprintf ('%%d.%%0%dd', digits), floor (whole / scale), mod (whole, scale));
end

function w = weight (x)
  w = zeros (size (x));
  while (any (x(:)))
    w += mod (x, 2);
    x = floor (x / 2);
  end
end

function m = binary (n)
  % every word of n bits, one to a row
  m = mod (floor ((0:2 ^ n - 1)' ./ 2 .^ (n - 1:-1:0)), 2);
end

function s = syndrome (word)
  checks = [6, 3, 5, 7, 4, 2, 1];
  s = 0;
  for i = 1:7
    if (bitget (word, i))
      s = bitxor (s, checks(i));
    end
  end
end

function t = hamming_table ()
  checks = [6, 3, 5, 7, 4, 2, 1];
  t = 0:127;
  for w = 0:127
    s = syndrome (w);
    if (s)
      t(w + 1) = bitxor (w, 2 ^ (find (checks == s) - 1));
    end
  end
end

function t = extended_table ()
  checks = [6, 3, 5, 7, 4, 2, 1];
  t = 0:255;
  for w = 0:255
    if (mod (weight (w), 2))
      s = syndrome (mod (w, 128));
      if (s)
        t(w + 1) = bitxor (w, 2 ^ (find (checks == s) - 1));
      else
        t(w + 1) = bitxor (w, 128);
      end
    end
  end
end

function out = swap (lines)
  n = columns (lines);
  out = zeros (size (lines));
  for i = 1:n
    for j = 1:n
      out(:, j) += bitget (lines(:, i), j) * 2 ^ (i - 1);
    end
  end
end

function out = one_pass (lines, table)
  out = swap (reshape (table(lines + 1), size (lines)));
end

function lines = arrays (places, n)
  lines = zeros (rows (places), n);
  for k = 1:columns (places)
    p = places(:, k) - 1;
    at = sub2ind (size (lines), (1:rows (places))', floor (p / n) + 1);
    lines(at) += 2 .^ mod (p, n);
  end
end

function counts = wrong_after (places, n, table, passes)
  lines = arrays (places, n);
  counts = [];
  done = 0;
  for target = passes
    while (done < target)
      lines = one_pass (lines, table);
      done++;
    end
    counts(end + 1) = sum (any (lines, 2));
  end
end

function s = array_text (lines, n)
  s = strjoin (arrayfun (@(w) bits (bitget (w, 1:n)), lines, 'UniformOutput', false), '/');
end

function c = times4 (a, b)
  if (a == 0 || b == 0)
    c = 0;
  else
    c = mod (a + b - 2, 3) + 1;
  end
end

function c = outer5 (a, b)
  c = [a, bitxor(a, b), bitxor(a, times4 (2, b)), bitxor(a, times4 (3, b)), b];
end

function w = pair_word (s)
  w = [floor(s / 2), mod(s, 2), mod(floor (s / 2) + s, 2)];
end

function [symbols, failed] = split15 (places)
  word = zeros (3, 5);
  word(places) = 1;
  symbols = 2 * word(1, :) + word(2, :);
  failed = find (mod (sum (word), 2));
end

function ok = plain15 (places)
  ok = sum (split15 (places) != 0) <= 1;
end

function ok = gmd15 (places, words)
  [symbols, failed] = split15 (places);
  order = [failed, setdiff(1:5, failed)];
  charge = 2 * (symbols != words);
  charge(:, failed) = 1;
  for e = [3, 1]
    kept = order(e + 1:end);
    t = sum (symbols(kept) != words(:, kept), 2);
    hit = find (2 * t + e < 4 & sum (charge, 2) < 4, 1);
    if (! isempty (hit))
      ok = ! any (words(hit, :));
      return;
    end
  end
  ok = false;
end

function t = table8 ()
  power = [1, 2, 4, 3, 6, 7, 5];
  t = zeros (8, 8);
  for a = 1:7
    for b = 1:7
      t(a + 1, b + 1) = power(mod (find (power == a) + find (power == b) - 2, 7) + 1);
    end
  end
end

function total = lightest (m, count)
  total = 0;
  j = 2;
  while (count > 0)
    words = nchoosek (2 * m, j);
    if (j <= m)
      words -= 2 * nchoosek (m, j);
    end
    used = min (count, words);
    total += used * j;
    count -= used;
    j++;
  end
end

function w = label_word (a, b, c)
  w = mod (a * [0, 0, 0, 1] + floor (b / 2) * [0, 0, 1, 1] + mod (b, 2) * [0, 1, 0, 1] + c * [1, 1, 1, 1], 2);
end

function counts = multilevel_weights (first, second, third)
  % counts(w + 1) is the number of words of weight w
  heavy = zeros (2, 4, 2);
  for a = 0:1
    for b = 0:3
      for c = 0:1
        heavy(a + 1, b + 1, c + 1) = sum (label_word (a, b, c));
      end
    end
  end
  n = columns (first);
  counts = zeros (1, 4 * n + 1);
  for i = 1:rows (first)
    for j = 1:rows (second)
      at = sub2ind ([2, 4], first(i, :) + 1, second(j, :) + 1);
      zero = heavy(:, :, 1)(at);
      one = heavy(:, :, 2)(at);
      w = sum (zero) + third * (one - zero)';
      counts += accumarray (w + 1, 1, [4 * n + 1, 1])';
    end
  end
end

function s = odd_lines (full, flips)
  for k = 1:rows (flips)
    full(flips(k, 1), flips(k, 2)) = 1 - full(flips(k, 1), flips(k, 2));
  end
  r = bits (find (mod (sum (full, 2), 2))');
  c = bits (find (mod (sum (full, 1), 2)));
  if (isempty (r)) r = '-'; end
  if (isempty (c)) c = '-'; end
  s = sprintf ('rows %s columns %s', r, c);
end

function square ()
  head ('a square of bits');
  table = [1, 0, 1; 0, 1, 1; 1, 1, 1];
  full = [table, mod(sum (table, 2), 2)];
  full = [full; mod(sum (full, 1), 2)];
  show ('the coded square', strjoin (cellfun (@bits, num2cell (full, 2)', 'UniformOutput', false), '/'), ...
        '1010/0110/1111/0011');
  show ('odd parities, one error at row 2, column 3', odd_lines (full, [2, 3]), 'rows 2 columns 3');
  show ('odd parities, errors at columns 1 and 3 of row 2', odd_lines (full, [2, 1; 2, 3]), 'rows - columns 13');
  show ('odd parities, errors at rows 1, 3 and columns 2, 4', ...
        odd_lines (full, [1, 2; 1, 4; 3, 2; 3, 4]), 'rows - columns -');
end

function product ()
  head ('row then column decoding of the (49, 16, 9) code');
  table = hamming_table ();
  start = [3, 3, 0, 0, 0, 0, 0];
  show ('four errors', array_text (start, 7), '1100000/1100000/0000000/0000000/0000000/0000000/0000000');
  after = table(start + 1);
  show ('after the rows', array_text (after, 7), '1110000/1110000/0000000/0000000/0000000/0000000/0000000');
  cols = swap (table(swap (after) + 1));
  show ('after the columns', array_text (cols, 7), '1110000/1110000/1110000/0000000/0000000/0000000/0000000');
  show ('errors now', sum (weight (cols)), '9');
  both = [cols, swap(cols)];
  show ('every line is a codeword', all (table(both + 1) == both), 'True');
  show ('places changed by the decoder', sum (weight (bitxor (start, cols))), '5');
  stated = {'49', '1176', '18424', '211876'; '0', '0', '0', '9261'};
  for errors = 1:4
    show (sprintf ('patterns of %d', errors), nchoosek (49, errors), stated{1, errors});
    show ('  wrong after two passes', wrong_after (nchoosek (1:49, errors), 7, table, 2), stated{2, errors});
  end
  show ('two rows with two errors each', nchoosek (7, 2) ^ 3, '9261');
  show ('percent of the patterns of 4', half_up (100 * 9261 / 211876, 2), '4.37');

  head ('passes over the (64, 16, 16) code');
  table = extended_table ();
  lines = [5, 0, 0, 36, 0, 0, 0, 0];
  show ('four errors in rows 1 and 4', array_text (lines(1:4), 8), '10100000/00000000/00000000/00100100');
  seen = [];
  for k = 1:4
    lines = one_pass (lines, table);
    seen(end + 1) = sum (weight (lines));
  end
  show ('errors after passes 1 to 4', list (seen), '4 2 0 0');
  show ('patterns of 4', nchoosek (64, 4), '635376');
  counts = wrong_after (nchoosek (1:64, 4), 8, table, [2, 3, 4]);
  show ('wrong after 2, 3 and 4 passes', list (counts), '10192 784 784');
  show ('two by two squares', nchoosek (8, 2) ^ 2, '784');
  show ('two rows with two errors each that share one column', 28 * 8 * 7 * 6, '9408');
  show ('percent wrong after 2 and 3 passes', ...
        [half_up(100 * counts(1) / 635376, 2), ' ', half_up(100 * counts(2) / 635376, 2)], '1.60 0.12');
end

function [product_rows, level_rows] = read_record ()
  here = fileparts (mfilename ('fullpath'));
  text = strsplit (strtrim (fileread (fullfile (here, '..', 'data', 'ch75', 'simulation.txt'))), "\n");
  product_rows = level_rows = [];
  for i = 1:numel (text)
    if (strncmp (text{i}, 'product ', 8))
      product_rows(end + 1, :) = sscanf (text{i}(9:end), '%d')';
    elseif (strncmp (text{i}, 'multilevel ', 11))
      level_rows(end + 1, :) = sscanf (text{i}(12:end), '%d')';
    end
  end
end

function record ()
  head ('random patterns in the (64, 16, 16) code, from the record');
  stated = {'1.59 0.12 0.12 0.12', '7.31 0.76 0.76 0.76', '19.11 2.95 2.61 2.61', '37.01 8.77 6.60 6.60', ...
            '57.82 20.47 14.06 13.93', '77.13 38.94 26.28 25.51', '90.34 60.61 43.43 41.08', ...
            '97.13 80.36 63.45 59.03', '99.43 92.83 81.66 76.53', '99.88 98.15 93.31 89.46', ...
            '99.98 99.67 98.39 96.76', '100.00 99.95 99.69 99.31', '100.00 100.00 99.98 99.92'};
  r = read_record ();
  for i = 1:rows (r)
    share = arrayfun (@(v) half_up (100 * v / r(i, 2), 2), r(i, 3:6), 'UniformOutput', false);
    show (sprintf ('%d errors, percent wrong after 2, 3, 4 passes and at the end', r(i, 1)), ...
          strjoin (share, ' '), stated{i});
  end
  show ('words for each number of errors', list (unique (r(:, 2))), '200000');
  show ('8 errors: wrong at the end, stalled, wrong codeword, still changing', list (r(5, 6:9)), '27864 27147 0 717');
  show ('12 errors: wrong at the end, stalled, wrong codeword, still changing', list (r(9, 6:9)), ...
        '153051 103398 512 49141');
end

function concatenated ()
  head ('the (15, 4, 8) concatenated code');
  words = [];
  for a = 0:3
    for b = 0:3
      words(end + 1, :) = outer5 (a, b);
    end
  end
  show ('outer word of (1, omega)', bits (outer5 (1, 2)), '13202');
  inner = arrayfun (@(s) bits (pair_word (s)), outer5 (1, 2), 'UniformOutput', false);
  show ('its inner words', strjoin (inner, ' '), '011 110 101 000 101');
  outer = sort (sum (words != 0, 2));
  show ('outer weights', sprintf ('%d then %d to %d', outer([1, 2, end])), '0 then 4 to 4');
  whole = [];
  for i = 1:16
    whole(i) = sum (arrayfun (@(s) sum (pair_word (s)), words(i, :)));
  end
  whole = sort (whole);
  show ('weights of the whole code', sprintf ('%d then %d to %d', whole([1, 2, end])), '0 then 8 to 8');
  stated = {'15 15 15', '105 65 105', '455 135 455', '1365 155 60', '3003 101 330'};
  for errors = 1:5
    patterns = nchoosek (1:15, errors);
    plain = gmd = 0;
    for i = 1:rows (patterns)
      plain += plain15 (patterns(i, :));
      gmd += gmd15 (patterns(i, :), words);
    end
    show (sprintf ('%d errors: patterns, corrected in two stages, corrected by GMD', errors), ...
          list ([rows(patterns), plain, gmd]), stated{errors});
  end
  show ('three errors at places 1, 2 and 4, two stages', plain15 ([1, 2, 4]), 'False');
  show ('three errors at places 1, 2 and 4, GMD', gmd15 ([1, 2, 4], words), 'True');
end

function justesen ()
  head ('a Justesen code from GF(8)');
  power = [1, 2, 4, 3, 6, 7, 5];
  t = table8 ();
  x = 1:7;
  inner = pairs = [];
  for g = power
    y = t(g + 1, x + 1);
    inner(end + 1) = min (weight (x) + weight (y));
    pairs = [pairs, 8 * x + y];
  end
  show ('inner distances for alpha^0 to alpha^6', bits (inner), '2223322');
  met = accumarray (pairs', 1);
  show ('words met, and the most codes that share one', list ([sum(met > 0), max(met)]), '49 1');
  messages = floor (binary (12) * kron (eye (4), [4; 2; 1]));
  total = zeros (4096, 1);
  for g = power
    value = zeros (4096, 1);
    for k = 4:-1:1
      value = bitxor (t(g + 1, value + 1)', messages(:, k));
    end
    total += weight (value) + weight (t(g + 1, value + 1)');
  end
  show ('least weight of the (42, 12) code', min (total(2:end)), '9');
  stated = {'7 42 12 4 8 0.190', '15 120 32 8 16 0.133', '255 4080 1024 128 320 0.078', ...
            '4095 98280 24576 2048 6320 0.064', '65535 2097120 524288 32768 126720 0.060'};
  sizes = [3, 4, 8, 12, 16];
  for i = 1:5
    m = sizes(i);
    n = 2 ^ m - 1;
    k = 2 ^ (m - 1);
    bound = lightest (m, n - k + 1);
    show (sprintf ('m = %d: N, length, dimension, D, bound, bound over length', m), ...
          [list([n, 2 * m * n, m * k, n - k + 1, bound]), ' ', half_up(bound / (2 * m * n), 3)], stated{i});
  end
  low = 0;
  high = 0.5;
  for i = 1:60
    mid = (low + high) / 2;
    if (-mid * log2 (mid) - (1 - mid) * log2 (1 - mid) < 0.5)
      low = mid;
    else
      high = mid;
    end
  end
  show ('the fraction whose binary entropy is 1/2', half_up (low, 3), '0.110');
end

function multilevel ()
  head ('three levels over the chain (4, 4), (4, 3), (4, 1)');
  stated = {'0000 0101 0011 0110', '0001 0100 0010 0111'};
  for a = 0:1
    blocks = arrayfun (@(b) bits (label_word (a, b, 0)), 0:3, 'UniformOutput', false);
    show (sprintf ('blocks of labels %d b 0', a), strjoin (blocks, ' '), stated{a + 1});
  end
  first = [0, 0, 0, 0; 1, 1, 1, 1];
  two = binary (8);
  second = 2 * two(:, 1:2:7) + two(:, 2:2:8);
  second = second(! mod (sum (two(:, 1:2:7), 2), 2) & ! mod (sum (two(:, 2:2:8), 2), 2), :);
  third = binary (4);
  counts = multilevel_weights (first, second, third);
  show ('words of the (16, 11) code', sum (counts), '2048');
  show ('least weight and its words', list ([find(counts(2:end), 1), counts(5)]), '4 140');
  odd = multilevel_weights (first(2, :), second, third);
  show ('of those, with first label 1', odd(5), '64');
  show ('four odd blocks of weight 1', 4 ^ 4, '256');
  show ('neighbors met level by level', 256 + counts(5) - odd(5), '332');
  show ('332 over 140', half_up (332 / 140, 2), '2.37');

  ext = mod (binary (4) * [1, 0, 0, 0, 1, 1, 0, 1; 0, 1, 0, 0, 0, 1, 1, 1; ...
                           0, 0, 1, 0, 1, 0, 1, 1; 0, 0, 0, 1, 1, 1, 1, 0], 2);
  pairs = kron (2 * ext, ones (16, 1)) + repmat (ext, 16, 1);
  even = binary (8);
  even = even(! mod (sum (even, 2), 2), :);
  counts = multilevel_weights ([zeros(1, 8); ones(1, 8)], pairs, even);
  show ('words of the (32, 16) code', sum (counts), '65536');
  show ('least weight and its words', list ([find(counts(2:end), 1), counts(9)]), '8 620');

  head ('one error that passes from level to level');
  values = [1, 1, 1, -0.2, 1, 1, 1, -0.2, 1, 1, 1, -0.2, 1, 1, -0.2, 1];
  best = [Inf, Inf];
  ones_in = [0, 0];
  for i = 1:2
    for j = 1:rows (second)
      for k = 1:rows (third)
        word = [];
        for p = 1:4
          word = [word, label_word(first(i, p), second(j, p), third(k, p))];
        end
        cost = sum (abs (values((values < 0) != word)));
        if (cost < best(i) - 1e-9)
          best(i) = cost;
          ones_in(i) = sum (word);
        end
      end
    end
  end
  free = [0, 0];
  for a = 0:1
    for j = 1:4
      y = values(4 * j - 3:4 * j);
      least = Inf;
      for b = 0:3
        for c = 0:1
          least = min (least, sum (abs (y((y < 0) != label_word (a, b, c)))));
        end
      end
      free(a + 1) += least;
    end
  end
  show ('costs of a = 0 and a = 1 at the first level', [half_up(free(1), 1), ' ', half_up(free(2), 1)], '0.8 0.0');
  show ('least costs of codewords with a = 0 and a = 1', [half_up(best(1), 1), ' ', half_up(best(2), 1)], '0.8 1.2');
  show ('ones in the best codeword with a = 0', ones_in(1), '0');

  head ('eight points on a circle');
  squares = arrayfun (@(n) half_up (4 * sin (pi / n) ^ 2, 3), [8, 4, 2], 'UniformOutput', false);
  show ('squared distances of the subsets', strjoin (squares, ' '), '0.586 2.000 4.000');
  show ('eight times the first', half_up (8 * 4 * sin (pi / 8) ^ 2, 2), '4.69');
  show ('a factor of 2 in decibels', half_up (10 * log10 (2), 2), '3.01');

  head ('level by level against a joint decision, from the record');
  stated = {'200000 9416 7817 1.20', '200000 2797 2117 1.32', '400000 1091 710 1.54', '1000000 332 196 1.69'};
  [~, r] = read_record ();
  for i = 1:rows (r)
    show (sprintf ('%d dB: words, wrong by levels, wrong jointly, ratio', r(i, 1)), ...
          [list(r(i, 2:4)), ' ', half_up(r(i, 3) / r(i, 4), 2)], stated{i});
  end
end

function main ()
  square ();
  product ();
  record ();
  concatenated ();
  justesen ();
  multilevel ();
  disp ('All chapter 75 numbers reproduced.');
end

main ();
