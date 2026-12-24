% Reproduce the numbers in chapter 73 of Error Correction Coding,
% "Trellises for Block Codes".
%
%     octave --no-window-system --norc --quiet octave/ch73_trellises_for_block_codes.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch73_trellises_for_block_codes.py and prints the same lines, which tools/compare-routes.sh checks.

1;

function show (label, value, stated)
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function show_int (label, value, stated)
  show (label, sprintf ('%d', value), sprintf ('%d', stated));
end

function show_true (label, value)
  names = {'False', 'True'};
  show (label, names{1 + (value != 0)}, 'True');
end

function head (title)
  printf ('== %s\n', title);
end

function s = listed (values)
  s = sprintf (',%d', values);
  s = s(2:end);
end

% The rows of a zero-one matrix as bit strings with commas between them.
function s = bit_rows (m)
  s = strjoin (cellstr (char (m + '0'))', ',');
end

% A generator or check matrix from its rows, given as strings.
function m = rows_of (varargin)
  m = double (char (varargin{:})) - '0';
end

% All codewords, with message bit 1 as the most significant bit of the index.
function words = codewords (gen)
  words = zeros (1, columns (gen));
  for r = 1:rows (gen)
    next = zeros (2 * rows (words), columns (gen));
    next(1:2:end, :) = words;
    next(2:2:end, :) = mod (words + gen(r, :), 2);
    words = next;
  end
end

function yes = null_check (gen, check)
  yes = ! any (any (mod (gen * check', 2)));
end

% Rows of RM(degree, m), with x1 as the fastest-changing variable.
function g = reed_muller (m, degree)
  points = 0:2 ^ m - 1;
  g = ones (1, 2 ^ m);
  for d = 1:degree
    chosen = nchoosek (1:m, d);
    for r = 1:rows (chosen)
      value = ones (1, 2 ^ m);
      for j = chosen(r, :)
        value = value .* mod (floor (points / 2 ^ (j - 1)), 2);
      end
      g(end + 1, :) = value;
    end
  end
end

% [I | B] of the chapter on Golay codes. Row i of the block is shifted i places to the left.
function g = golay ()
  b0 = rows_of ('110111000101');
  b = zeros (12, 12);
  for i = 0:10
    b(i + 1, 1:11) = b0(mod (i + (0:10), 11) + 1);
    b(i + 1, 12) = 1;
  end
  b(12, 1:11) = 1;
  g = [eye(12), b];
end

% The codes of the chapter, each with a generator matrix and a parity-check matrix.
function c = make_codes ()
  c.names = {'(4,3)', '(5,2)', '(6,3)', '(7,4)', '(8,4)', '(16,5)', '(16,11)', '(24,12)'};
  c.gen = {rows_of('1001', '0101', '0011'), ...
           rows_of('10110', '01101'), ...
           rows_of('100110', '010011', '001111'), ...
           rows_of('1110000', '1001100', '0101010', '1101001'), ...
           reed_muller(3, 1), reed_muller(4, 1), reed_muller(4, 2), golay()};
  c.check = {rows_of('1111'), ...
             rows_of('11100', '10010', '01001'), ...
             rows_of('101100', '111010', '011001'), ...
             rows_of('0001111', '0110011', '1010101'), ...
             reed_muller(3, 1), reed_muller(4, 2), reed_muller(4, 1), golay()};
end

function [gen, check] = code (c, name)
  k = find (strcmp (c.names, name));
  gen = c.gen{k};
  check = c.check{k};
end

% The syndrome trellis of a code, trimmed to the states on some codeword's path. cuts lists the times
% that are kept. A branch is a row with the state it leaves, its label as a number and the state it enters.
function t = trellis (gen, check, cuts)
  n = columns (gen);
  if (nargin < 3)
    cuts = 0:n;
  end
  words = codewords (gen);
  column = (2 .^ (rows (check) - 1:-1:0)) * check;
  path = zeros (rows (words), n + 1);
  for j = 1:n
    path(:, j + 1) = bitxor (path(:, j), column(j) * words(:, j));
  end
  t.n = n;
  t.cuts = cuts;
  t.states = {};
  t.branches = {};
  for i = 1:numel (cuts)
    t.states{i} = unique (path(:, cuts(i) + 1));
  end
  for i = 1:numel (cuts) - 1
    a = cuts(i);
    b = cuts(i + 1);
    label = words(:, a + 1:b) * (2 .^ (b - a - 1:-1:0))';
    t.branches{i} = unique ([path(:, a + 1), label, path(:, b + 1)], 'rows');
  end
end

function p = profile (t)
  p = cellfun (@numel, t.states);
end

function p = branch_profile (t)
  p = cellfun (@rows, t.branches);
end

% Additions and comparisons, counted as the section on sections counts them.
function [additions, comparisons] = operations (t)
  additions = 0;
  comparisons = 0;
  for i = 1:numel (t.branches)
    section = t.branches{i};
    len = t.cuts(i + 1) - t.cuts(i);
    classes = numel (unique (min (section(:, 2), 2 ^ len - 1 - section(:, 2))));
    pairs = rows (unique (section(:, [1, 3]), 'rows'));
    additions += classes * (len - 1) + pairs;
    comparisons += rows (section) - pairs;
    comparisons += pairs - numel (t.states{i + 1});
  end
end

% Viterbi decoding of many received words at once, one word to a row, for sections of one bit.
% table{i} holds the best sums at time i - 1, one column to a state.
function [total, word, number, table] = viterbi (t, values)
  trials = rows (values);
  best = zeros (trials, 1);
  number = ones (trials, 1);
  kept = zeros (trials, t.n, 1);
  table = {best};
  for i = 1:t.n
    from = t.states{i};
    into = t.states{i + 1};
    new = -Inf (trials, numel (into));
    path = zeros (trials, t.n, numel (into));
    count = zeros (trials, numel (into));
    section = t.branches{i};
    for r = 1:rows (section)
      a = find (from == section(r, 1));
      b = find (into == section(r, 3));
      bit = section(r, 2);
      sums = best(:, a) + (1 - 2 * bit) * values(:, i);
      tie = sums == new(:, b);
      count(tie, b) += number(tie, a);
      better = sums > new(:, b);
      new(better, b) = sums(better);
      count(better, b) = number(better, a);
      path(better, :, b) = kept(better, :, a);
      path(better, i, b) = bit;
    end
    best = new;
    kept = path;
    number = count;
    table{i + 1} = best;
  end
  total = best(:, 1);
  word = kept(:, :, 1);
  number = number(:, 1);
end

function [s, e] = span_of (word)
  ones_at = find (word);
  s = ones_at(1);
  e = ones_at(end);
end

function s = span_text (m)
  parts = {};
  for r = 1:rows (m)
    [a, b] = span_of (m(r, :));
    parts{r} = sprintf ('%d-%d', a, b);
  end
  s = strjoin (parts, ' ');
end

% Row additions until all starts differ and all ends differ. The row with the longer span is replaced,
% and the later one if the spans are equally long.
function m = spans_reduce (m)
  again = true;
  while (again)
    again = false;
    for i = 1:rows (m) - 1
      for j = i + 1:rows (m)
        [si, ei] = span_of (m(i, :));
        [sj, ej] = span_of (m(j, :));
        if (si == sj || ei == ej)
          if (ei - si > ej - sj)
            m(i, :) = mod (m(i, :) + m(j, :), 2);
          else
            m(j, :) = mod (m(j, :) + m(i, :), 2);
          end
          again = true;
          break;
        end
      end
      if (again)
        break;
      end
    end
  end
end

function [states, branches] = active_profile (m)
  n = columns (m);
  s = zeros (rows (m), 1);
  e = s;
  for r = 1:rows (m)
    [s(r), e(r)] = span_of (m(r, :));
  end
  states = 2 .^ sum (s <= (0:n) & (0:n) < e, 1);
  branches = 2 .^ sum (s <= (1:n) & (1:n) <= e, 1);
end

% The profile from the state-space theorem, by counting past and future codewords.
function p = subcode_profile (gen)
  words = codewords (gen);
  n = columns (gen);
  p = zeros (1, n + 1);
  for t = 0:n
    past = sum (! any (words(:, t + 1:end), 2));
    future = sum (! any (words(:, 1:t), 2));
    p(t + 1) = rows (words) / (past * future);
  end
end

% Every order of the coordinates: the different profiles in rows, and the number of orders of each.
function [found, counts] = order_search (gen)
  words = codewords (gen);
  n = columns (gen);
  masks = words * (2 .^ (0:n - 1))';
  full = 2 ^ n - 1;
  inside = zeros (1, full + 1);
  for s = 0:full
    inside(s + 1) = sum (bitand (masks, full - s) == 0);
  end
  states = rows (words) ./ (inside .* fliplr (inside));
  orders = perms (0:n - 1);
  sets = [zeros(rows (orders), 1), cumsum(2 .^ orders, 2)];
  profiles = reshape (states(sets + 1), size (sets));
  [found, ~, which] = unique (profiles, 'rows');
  counts = accumarray (which(:), 1);
end

% Places 1 to 4, then four new places at a time from the five codewords of weight 8 that have ones in
% places 1 to 4, taken in the order of their lowest new place.
function [order, number] = golay_order ()
  words = codewords (golay ());
  words = words(sum (words, 2) == 8 & all (words(:, 1:4), 2), :);
  number = rows (words);
  blocks = zeros (number, 4);
  for r = 1:number
    blocks(r, :) = find (words(r, 5:end)) + 4;
  end
  blocks = sortrows (blocks)';
  order = [1:4, blocks(:)'];
end

% x becomes 16807 x mod 2^31 - 1. A value is a whole number from -9 to 9.
function [values, x] = draw (x, trials, n)
  values = zeros (1, trials * n);
  for i = 1:trials * n
    x = mod (16807 * x, 2147483647);
    values(i) = mod (floor (x / 65536), 19) - 9;
  end
  values = reshape (values, n, trials)';
end

function main ()
  c = make_codes ();

  head ('The parity code as a graph');
  [gen, check] = code (c, '(4,3)');
  parity = trellis (gen, check);
  show_int ('codewords of the (4,3) code', rows (codewords (gen)), 8);
  show ('states', listed (profile (parity)), '1,2,2,2,1');
  show ('branches', listed (branch_profile (parity)), '2,4,4,2');
  show_int ('all branches', sum (branch_profile (parity)), 12);
  show_int ('bits in the list of codewords', 8 * 4, 32);

  head ('The syndrome trellis of the (5,2) code');
  [gen, check] = code (c, '(5,2)');
  five = trellis (gen, check);
  show_true ('generator passes the checks', null_check (gen, check));
  show ('states', listed (profile (five)), '1,2,4,4,2,1');
  show ('branches', listed (branch_profile (five)), '2,4,4,4,2');
  stated = {'000,110', '000,011,101,110', '000,001,010,011', '000,001'};
  for t = 1:4
    names = strjoin (cellstr (dec2bin (five.states{t + 1}, 3))', ',');
    show (sprintf ('states at time %d', t), names, stated{t});
  end
  reach = 0;
  sizes = 1;
  for column = [6, 5, 4, 2, 1]
    reach = unique ([reach; bitxor(reach, column)]);
    sizes(end + 1) = numel (reach);
  end
  show ('states before trimming', listed (sizes), '1,2,4,8,8,8');

  head ('Past and future subcodes');
  for k = 1:numel (c.names)
    gen = c.gen{k};
    t = trellis (gen, c.check{k});
    [states, branches] = active_profile (spans_reduce (gen));
    same = isequal (profile (t), subcode_profile (gen)) && isequal (states, profile (t)) ...
           && isequal (branches, branch_profile (t));
    show_true (sprintf ('%s: syndromes, subcodes and spans agree', c.names{k}), ...
               same && null_check (gen, c.check{k}));
  end

  head ('Spans of the (8,4) code');
  [gen, check] = code (c, '(8,4)');
  show ('rows', bit_rows (gen), '11111111,01010101,00110011,00001111');
  show ('spans', span_text (gen), '1-8 2-8 3-8 5-8');
  oriented = [mod(gen(1:3, :) + gen(4, :), 2); gen(4, :)];
  show ('rows after three additions', bit_rows (oriented), '11110000,01011010,00111100,00001111');
  show ('spans after', span_text (oriented), '1-4 2-7 3-6 5-8');
  [states, branches] = active_profile (oriented);
  show ('states', listed (states), '1,2,4,8,4,8,4,2,1');
  show ('branches', listed (branches), '2,4,8,8,8,8,4,2');
  show_true ('the same from syndromes', isequal (profile (trellis (gen, check)), states));

  head ('The order of the coordinates');
  swapped = [1, 2, 3, 5, 4, 6, 7, 8];
  other = trellis (gen(:, swapped), check(:, swapped));
  show ('states with places 4 and 5 exchanged', listed (profile (other)), '1,2,4,8,16,8,4,2,1');
  show ('branches with places 4 and 5 exchanged', listed (branch_profile (other)), '2,4,8,16,16,8,4,2');
  [additions, comparisons] = operations (other);
  show_int ('additions with places 4 and 5 exchanged', additions, 60);
  show_int ('comparisons with places 4 and 5 exchanged', comparisons, 15);
  [found, counts] = order_search (gen);
  show_int ('orders of 8 places', sum (counts), 40320);
  show_int ('different profiles', rows (found), 2);
  show_int ('orders with 4 states at time 4', ...
            counts(ismember (found, [1, 2, 4, 8, 4, 8, 4, 2, 1], 'rows')), 8064);
  show_int ('orders with 16 states at time 4', ...
            counts(ismember (found, [1, 2, 4, 8, 16, 8, 4, 2, 1], 'rows')), 32256);
  show_int ('codewords of weight 4', sum (sum (codewords (gen), 2) == 4), 14);

  head ('Sections');
  cuts = {0:8, 0:2:8, [0, 4, 8], [0, 8]};
  states = {'1,2,4,8,4,8,4,2,1', '1,4,4,4,1', '1,4,1', '1,1'};
  branches = {'2,4,8,8,8,8,4,2', '4,8,8,4', '8,8', '16'};
  counts = [44, 11; 32, 11; 32, 11; 57, 15];
  for k = 1:4
    t = trellis (gen, check, cuts{k});
    [additions, comparisons] = operations (t);
    name = sprintf ('%d sections', numel (cuts{k}) - 1);
    show ([name, ', states'], listed (profile (t)), states{k});
    show ([name, ', branches'], listed (branch_profile (t)), branches{k});
    show_int ([name, ', additions'], additions, counts(k, 1));
    show_int ([name, ', comparisons'], comparisons, counts(k, 2));
    show_int ([name, ', together'], additions + comparisons, sum (counts(k, :)));
  end

  head ('Viterbi decoding by hand');
  [total, word, number, table] = viterbi (parity, [9, -1, 11, 8]);
  show ('best sums for even, in tenths', listed (cellfun (@(x) x(1), table)), '0,9,8,19,27');
  show ('best sums for odd, in tenths', listed (cellfun (@(x) x(2), table(2:4))), '-9,10,21');
  show ('decision', bit_rows (word), '0000');
  show_int ('words with that sum', number, 1);

  head ('Operations against a search through all codewords');
  names = {'(7,4)', '(8,4)', '(16,5)', '(16,11)', '(24,12)'};
  stated = [8, 36, 11, 112, 15; 8, 44, 11, 128, 15; 16, 172, 23, 512, 31; ...
            16, 252, 103, 32768, 2047; 4096, 16380, 4095, 98304, 4095];
  for r = 1:5
    [gen, check] = code (c, names{r});
    t = trellis (gen, check);
    [additions, comparisons] = operations (t);
    [k, n] = size (gen);
    name = names{r};
    show_int ([name, ', most states'], max (profile (t)), stated(r, 1));
    show_int ([name, ', additions'], additions, stated(r, 2));
    show_int ([name, ', comparisons'], comparisons, stated(r, 3));
    show_int ([name, ', branches less states plus 1'], ...
              sum (branch_profile (t)) - sum (profile (t)) + 1, stated(r, 3));
    show_int ([name, ', additions of the search'], n * 2 ^ k, stated(r, 4));
    show_int ([name, ', comparisons of the search'], 2 ^ k - 1, stated(r, 5));
  end

  head ('The Golay code in another order');
  [gen, check] = code (c, '(24,12)');
  [order, blocks] = golay_order ();
  show_int ('codewords of weight 8 on places 1 to 4', blocks, 5);
  show ('order', listed (order), '1,2,3,4,5,7,15,18,6,11,16,19,8,9,13,20,10,14,22,24,12,17,21,23');
  t = trellis (gen(:, order), check(:, order));
  show ('states', listed (profile (t)), ...
        '1,2,4,8,16,32,64,128,64,128,256,512,256,512,256,128,64,128,64,32,16,8,4,2,1');
  show_int ('most states', max (profile (t)), 512);
  [additions, comparisons] = operations (t);
  show_int ('additions', additions, 3580);
  show_int ('comparisons', comparisons, 895);

  head ('Random received words');
  x = 73;
  names = {'(4,3)', '(5,2)', '(7,4)', '(8,4)', '(16,5)', '(16,11)'};
  trials = [1000, 1000, 1000, 1000, 1000, 50];
  tied = [101, 67, 110, 105, 77, 10];
  for r = 1:6
    [gen, check] = code (c, names{r});
    t = trellis (gen, check);
    words = codewords (gen);
    [values, x] = draw (x, trials(r), t.n);
    sums = values * (1 - 2 * words)';
    top = max (sums, [], 2);
    [total, word, number] = viterbi (t, values);
    agree = total == top & sum (values .* (1 - 2 * word), 2) == top ...
            & ismember (word, words, 'rows') & number == sum (sums == top, 2);
    show_int ([names{r}, ', words that agree with the full search'], sum (agree), trials(r));
    show_int ([names{r}, ', words with a tie'], sum (number > 1), tied(r));
  end

  head ('The parity code and Wagner''s rule');
  [values, x] = draw (x, 1000, 4);
  [~, ~, ~, table] = viterbi (parity, values);
  fine = true (1000, 1);
  for t = 1:4
    r = abs (values(:, 1:t));
    parities = mod (sum (values(:, 1:t) < 0, 2), 2);
    for b = 0:columns (table{t + 1}) - 1
      stated = sum (r, 2) - 2 * (parities != b) .* min (r, [], 2);
      relevant = t < 4 | parities == b | b == 0;
      fine &= ! relevant | table{t + 1}(:, b + 1) == stated;
    end
  end
  show_int ('words on which both sums are as the theorem says', sum (fine), 1000);

  head ('Worked examples');
  [gen, check] = code (c, '(6,3)');
  oriented = [gen(1, :); mod(gen(2, :) + gen(3, :), 2); gen(3, :)];
  show ('(6,3) rows', bit_rows (oriented), '100110,011100,001111');
  show ('(6,3) states', listed (active_profile (oriented)), '1,2,4,8,4,2,1');
  show ('(6,3) states from syndromes', listed (profile (trellis (gen, check))), '1,2,4,8,4,2,1');
  [found, counts] = order_search (gen);
  parts = {};
  for r = 1:rows (found)
    parts{r} = sprintf ('%s:%d', listed (found(r, :)), counts(r));
  end
  show ('(6,3) profiles over all 720 orders', strjoin (parts, ' '), '1,2,4,4,4,2,1:288 1,2,4,8,4,2,1:432');
  tenths = [9, -4, 11, 2, -3, 8, -7, 5];
  [gen, check] = code (c, '(8,4)');
  [total, word, number] = viterbi (trellis (gen, check), tenths);
  show ('(8,4) decision', bit_rows (word), '01011010');
  show_int ('(8,4) correlation in tenths', total, 45);
  show_int ('(8,4) words with that sum', number, 1);
  signs = 1 - 2 * rows_of ('0000', '0101', '0011', '0110');
  one = abs (signs * tenths(1:4)')';
  two = abs (signs * tenths(5:8)')';
  show ('best sums of the first section', listed (one), '18,22,8,4');
  show ('best sums of the second section', listed (two), '3,23,7,1');
  show ('totals of the four states', listed (one + two), '21,45,15,5');
  [total, word, number, table] = viterbi (parity, [5, -5, 5, 5]);
  show_int ('tied parity word, best sum in tenths', total, 10);
  show_int ('tied parity word, words with that sum', number, 4);
  show ('tied parity word, even sums', listed (cellfun (@(x) x(1), table)), '0,5,0,5,10');
  show ('tied parity word, odd sums', listed (cellfun (@(x) x(2), table(2:4))), '-5,10,15');
  loose = trellis (rows_of ('110', '001'), rows_of ('110'));
  show ('a zero column, states', listed (profile (loose)), '1,2,1,1');
  show ('a zero column, branches', listed (branch_profile (loose)), '2,2,2');

  head ('Exercises');
  [additions, comparisons] = operations (trellis ([eye(5), ones(5, 1)], ones (1, 6)));
  show ('(6,5) parity code, additions and comparisons', listed ([additions, comparisons]), '20,9');
  t = trellis (ones (1, 5), rows_of ('11000', '01100', '00110', '00011'));
  show ('(5,1) repetition code, states', listed (profile (t)), '1,2,2,2,2,1');
  [additions, comparisons] = operations (t);
  show ('(5,1) repetition code, additions and comparisons', listed ([additions, comparisons]), '10,1');
  tenths = [4, -7, 2, 6, -9];
  [total, word, number, table] = viterbi (five, tenths);
  show ('(5,2) decision', bit_rows (word), '01101');
  show_int ('(5,2) correlation in tenths', total, 24);
  words = codewords (code (c, '(5,2)'));
  show ('(5,2) all four sums', listed (tenths * (1 - 2 * words)'), '-4,24,-28,8');
  show ('(5,2) sums at the last two states', listed (table{5}), '5,15');
  m = spans_reduce (code (c, '(7,4)'));
  show ('(7,4) rows', bit_rows (m), '1110000,0111100,0010110,0001111');
  show ('(7,4) states', listed (active_profile (m)), '1,2,4,4,8,4,2,1');

  printf ('All chapter 73 numbers reproduced.\n');
end

main ();
