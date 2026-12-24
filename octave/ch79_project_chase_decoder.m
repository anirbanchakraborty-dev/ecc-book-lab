% Recompute the numbers of chapter 79 of Error Correction Coding, "Project: A
% Chase Decoder".
%
%     octave --no-gui --quiet octave/ch79_project_chase_decoder.m
%
% The twin of python/ch79_project_chase_decoder.py. It prints the same lines and
% stops with exit code 1 at the first number that differs from the text. The
% simulated counts, the gate counts and the totals of the bench are read from
% data/ch79/. Sets of labels are kept as 32-bit masks, bit X for the label X.

1;

function show (label, value, stated)
  if isnumeric (value)
    value = strjoin (arrayfun (@(v) sprintf ('%d', v), value, 'UniformOutput', false), ' ');
  end
  if isnumeric (stated)
    stated = sprintf ('%d', stated);
  end
  if strcmp (value, stated)
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function out = product (a, b)
  out = 0;
  for k = 0:4
    if bitand (bitshift (b, -k), 1)
      out = bitxor (out, bitshift (a, k));
    end
  end
  for k = 8:-1:5
    if bitand (bitshift (out, -k), 1)
      out = bitxor (out, bitshift (37, k - 5));
    end
  end
end

function out = power_of (a, n)
  out = 1;
  for i = 1:n
    out = product (out, a);
  end
end

function out = x_sum (values)
  out = 0;
  for v = values(:)'
    out = bitxor (out, v);
  end
end

function [k, y, trace] = quadratic (s1, s3)
  cube = power_of (s1, 3);
  k = product (bitxor (s3, cube), power_of (cube, 30));
  y = x_sum ([k, power_of(k, 4), power_of(k, 16)]);
  trace = x_sum ([y, power_of(k, 2), power_of(k, 8)]);
end

function out = mask (labels)
  out = sum (pow2 (labels));
end

% The decoder of the text: the mask of the labels to flip, or -1 for a failure.
function out = closed_form (syndrome)
  parity = floor (syndrome / 1024);
  s1 = mod (floor (syndrome / 32), 32);
  s3 = mod (syndrome, 32);
  excess = bitxor (s3, power_of (s1, 3));
  out = -1;
  if parity
    if excess == 0
      out = mask (s1);
    end
  elseif s1 == 0
    if s3 == 0
      out = 0;
    end
  else
    [k, y, trace] = quadratic (s1, s3);
    if trace == 0
      x = product (s1, y);
      out = mask ([x, bitxor(x, s1)]);
    end
  end
end

% known(s + 1) is the mask of the pattern of at most two errors, or -1.
function known = table_of (column, labels, size_)
  known = -ones (1, size_);
  known(1) = 0;
  for i = 1:numel (labels)
    known(column(i) + 1) = mask (labels(i));
    for j = i + 1:numel (labels)
      known(bitxor (column(i), column(j)) + 1) = mask (labels([i j]));
    end
  end
end

function [count, unseen] = repeats (known, column, syndromes, choices)
  count = 0;
  unseen = 0;
  p = columns (choices);
  for c = 1:rows (choices)
    cells = choices(c, :);
    for s = 0:syndromes - 1
      clean = [];
      for k = 0:2 ^ p - 1
        g = bitxor (k, floor (k / 2));
        chosen = cells(bitand (floor (g ./ 2 .^ (0:p - 1)), 1) == 1);
        tested = mask (chosen);
        t = s;
        for x = chosen
          t = bitxor (t, column(x + 1));
        end
        found = known(t + 1);
        if found < 0
          continue;
        end
        flips = bitxor (tested, found);
        if bitand (tested, found)
          count = count + 1;
          unseen = unseen + ! any (clean == flips);
        else
          clean(end + 1) = flips;
        end
      end
    end
  end
end

function hand_example ()
  labels = [5 7 6 3 4 2 1 0];
  values = [-6 -2 5 1 7 4 3 6];
  z = double (values < 0);
  r = abs (values);
  show ('hand: decisions', z, '1 1 0 0 0 0 0 0');
  horner = 0;
  trail = [];
  cells = zeros (0, 2);
  held = {};
  for i = 1:8
    if i < 8
      horner = 2 * horner;
      if horner >= 8
        horner = bitxor (horner, 11);
      end
      horner = bitxor (horner, z(i));
    end
    trail(end + 1) = horner;
    cells = sortrows ([cells; r(i), i]);
    cells = cells(1:min (2, rows (cells)), :);
    held{end + 1} = strjoin (arrayfun (@(v) sprintf ('%d', v), labels(cells(:, 2)), 'UniformOutput', false), '/');
  end
  show ('hand: Horner', trail, '1 3 6 7 5 1 2 2');
  show ('hand: labels in the cells', strjoin (held, ' '), '5 7/5 7/6 3/7 3/7 3/7 3/7 3/7');
  show ('hand: parity', mod (sum (z), 2), 0);
  tested = cells(:, 2)';
  out = {};
  for k = 0:3
    g = bitxor (k, floor (k / 2));
    flips = tested(bitand (floor (g ./ [1, 2]), 1) == 1);
    s = horner;
    for j = flips
      s = bitxor (s, labels(j));
    end
    if mod (numel (flips), 2)
      flips = setxor (flips, find (labels == s));
      names = strjoin (arrayfun (@(v) sprintf ('%d', v), labels(flips), 'UniformOutput', false), '+');
      out{end + 1} = sprintf ('%s=%d', names, sum (r(flips)));
    elseif s
      out{end + 1} = 'none';
    else
      out{end + 1} = '-';
    end
  end
  show ('hand: candidates', strjoin (out, ' '), 'none 3+1=4 none 5+7=8');
  show ('hand: decided word', double (xor (z, ismember (labels, [3 1]))), '1 1 0 1 0 0 1 0');
  show ('hand: patterns {}, {3}, {3, 7}, {7} when the syndrome is 1, 7', ...
        [7, bitxor(7, 3), x_sum([7 3 7]), bitxor(7, 7)], '7 4 3 0');
end

function labels_and_cases (label, cube, column, known)
  x = 18;
  seen = [];
  for i = 1:32
    seen(end + 1) = x;
    if x == 1
      x = 0;
    else
      x = bitxor (floor (x / 2), 18 * mod (x, 2));
    end
  end
  same = {'different', 'same'};
  show ('labels by the shift', same{isequal(seen, label) + 1}, 'same');
  show ('first labels', label(1:6), '18 9 22 11 23 25');
  show ('last labels', label(end - 5:end), '16 8 4 2 1 0');
  show ('patterns of at most two errors', 1 + 32 + nchoosek (32, 2), 529);
  show ('their syndromes, all different', sum (known >= 0), 529);
  show ('syndromes', 2 ^ 11, 2048);
  show ('syndromes without a codeword within distance 2', 2048 - sum (known >= 0), 1519);
  differ = 0;
  for s = 0:2047
    differ = differ + (closed_form (s) != known(s + 1));
  end
  show ('closed form against the table, syndromes that differ', differ, 0);
  six = [18 9 22 11 21 19];
  show ('six labels, sum', x_sum (six), 0);
  show ('six labels, sum of cubes', x_sum (cube(six + 1)), 0);
  inner = table_of (mod (column(2:32), 1024), 1:31, 1024);
  different = 0;
  accepted = 0;
  for s = 0:2047
    found = inner(mod (s, 1024) + 1);
    if found >= 0
      accepted = accepted + 1;
      weight = sum (dec2bin (found) == '1');
      if mod (weight + floor (s / 1024), 2)
        found = found + 1;
        weight = weight + 1;
      end
      if weight > 2
        found = -1;
      end
    end
    different = different + (found != known(s + 1));
  end
  show ('inner decoder with the plausibility test, syndromes that differ', different, 0);
  show ('syndromes accepted without the test', accepted, 994);
  show ('of these with three flips', accepted - 529, 465);
end

function examples (cube)
  s1 = bitxor (18, 5);
  s3 = bitxor (cube(19), cube(6));
  show ('example: S1 and S3', [s1 s3], '23 9');
  show ('example: cube, excess, inverse', [cube(s1 + 1), bitxor(s3, cube(s1 + 1)), power_of(cube(s1 + 1), 30)], '27 18 31');
  [k, y, trace] = quadratic (s1, s3);
  show ('example: k and its powers 4 and 16', [k, power_of(k, 4), power_of(k, 16)], '29 25 20');
  show ('example: half-trace, trace', [y trace], '16 0');
  show ('example: labels', [product(s1, y), bitxor(product (s1, y), s1)], '18 5');
  [k, y, trace] = quadratic (1, 2);
  show ('failure: k, powers 4 and 16, half-trace, trace', [k, power_of(k, 4), power_of(k, 16), y, trace], '3 17 26 8 1');
  differ = 0;
  for s = 1:31
    differ = differ + (power_of (s, 28) != power_of (cube(s + 1), 30));
  end
  show ('power 28 against the inverse of the cube', differ, 0);
  show ('three labels 1, 4 and 8: S1 and S3', [x_sum([1 4 8]), x_sum(cube([2 5 9]))], '13 17');
  [k, y, trace] = quadratic (13, 17);
  show ('the same without the parity: k, half-trace, trace', [k y trace], '18 6 0');
  show ('its two labels', [product(13, y), bitxor(product (13, y), 13)], '11 6');
end

function restored (column, known)
  small = -ones (1, 16);
  small(1) = 0;
  small(9:16) = pow2 (0:7);
  choices = zeros (0, 3);
  for a = 0:7
    for b = 0:7
      for c = 0:7
        if a != b && a != c && b != c
          choices(end + 1, :) = [a b c];
        end
      end
    end
  end
  [count, unseen] = repeats (small, 8:15, 16, choices);
  show ('extended (8, 4) code: cases with a restored bit, not seen before', [count unseen], '4032 0');
  cells = [18 9 22 11; 0 1 2 3; 5 0 31 17; 30 7 12 21];
  [count, unseen] = repeats (known, column, 2048, cells);
  show ('extended (32, 21) code: the same', [count unseen], '4000 0');
end

function timing ()
  p = 1:4;
  show ('largest weight for p = 1 to 4', (p + 2) * 15, '45 60 75 90');
  show ('its bits', arrayfun (@(v) numel (dec2bin (v)), (p + 2) * 15), '6 6 7 7');
  show ('first bit out', 38 + 2 .^ p, '40 42 46 54');
  show ('last bit out', 69 + 2 .^ p, '71 73 77 85');
  show ('copy of the winner', 36 + 2 .^ p, '38 40 44 52');
  show ('the same for p = 5', 36 + 2 ^ 5, 68);
  show ('field multipliers for p = 3: columns, decoder, inverter', [3, 3, 2, 3 + 3 + 2], '3 3 2 8');
end

function [low, high] = wilson (k, n)
  z = 1.96;
  q = k / n;
  d = 1 + z * z / n;
  middle = (q + z * z / (2 * n)) / d;
  half = z * sqrt (q * (1 - q) / n + z * z / (4 * n * n)) / d;
  low = middle - half;
  high = middle + half;
end

function simulated (folder)
  lines = strsplit (strtrim (fileread (fullfile (folder, 'simulation.txt'))), "\n");
  c = struct ();
  for i = 1:numel (lines)
    pair = strsplit (lines{i}, ' ');
    c.(pair{1}) = str2double (pair{2});
  end
  n = c.words;
  show ('simulated words', n, 200000);
  ratio = 10 ^ (c.decibels / 10);
  show ('noise deviation in units of a', sprintf ('%.4f', sqrt (1 / (2 * 21 / 32 * ratio))), '0.5507');
  show ('the same in steps', sprintf ('%.2f', 8 * sqrt (1 / (2 * 21 / 32 * ratio))), '4.41');
  q = 0.5 * erfc (sqrt (21 / 32 * ratio));
  show ('channel bit error rate, formula', sprintf ('%.4f', q), '0.0347');
  right = 0;
  for j = 0:2
    right = right + nchoosek (32, j) * q ^ j * (1 - q) ^ (32 - j);
  end
  show ('more than two errors in 32, formula', sprintf ('%.4f', 1 - right), '0.0985');
  stated = {'hard', 19664, '0.0983', '0.0970 0.0996'; ...
            'chase', 1974, '0.0099', '0.0094 0.0103'; ...
            'built', 2123, '0.0106', '0.0102 0.0111'};
  for i = 1:3
    name = stated{i, 1};
    k = c.([name '_wrong']);
    show ([name ': wrong words'], k, stated{i, 2});
    show ([name ': rate'], sprintf ('%.4f', k / n), stated{i, 3});
    [low, high] = wilson (k, n);
    show ([name ': interval'], sprintf ('%.4f %.4f', low, high), stated{i, 4});
  end
  [hard_low, hard_high] = wilson (c.hard_wrong, n);
  [low, high] = wilson (c.built_wrong, n);
  show ('hard over built', sprintf ('%.1f', c.hard_wrong / c.built_wrong), '9.3');
  show ('the same from the ends of the intervals', sprintf ('%.1f %.1f', hard_low / high, hard_high / low), '8.8 9.8');
  show ('wrong with hard only, with built only', [c.hard_only c.built_only], '17592 51');
  more = c.built_not_chase;
  fewer = c.chase_not_built;
  show ('wrong with built and not with real numbers, and the reverse', [more fewer], '483 334');
  half = 1.96 * sqrt (more + fewer - (more - fewer) ^ 2 / n) / n;
  show ('difference of the two rates and half its interval, in units of 0.0001', ...
        sprintf ('%.2f %.2f', (more - fewer) / n * 1e4, half * 1e4), '7.45 2.80');
  show ('words without a codeword: hard, built', [c.hard_none c.built_none], '17992 157');
end

function v = field (text, name)
  hit = regexp (text, ['"' name '": (\d+)'], 'tokens', 'once');
  v = str2double (hit{1});
end

function row = design (text, label)
  from = strfind (text, ['"' label '": {']);
  part = text(from(1) + numel (label) + 5:end);
  part = part(1:index (part, '}'));
  row = [field(part, 'two_input'), field(part, 'not'), field(part, 'flip_flops'), field(part, 'depth'), field(part, 'memory_bits')];
end

function gates (folder)
  text = fileread (fullfile (folder, 'chase_gates.json'));
  stated = {'chase_decoder P=2', '1096 106 188 20 320'; ...
            'chase_decoder P=3', '1342 136 220 20 320'; ...
            'chase_decoder P=4', '1575 146 250 20 320'; ...
            'least_reliable P=3 RW=4 IW=5', '215 28 29 10 0'; ...
            'gray_syndrome P=3 M=11', '114 26 14 6 0'; ...
            'two_error_decoder', '321 33 26 20 0'; ...
            'flip_weight P=3', '107 18 0 17 0'; ...
            'syndrome_extended', '46 2 11 4 0'; ...
            'locator_sequence', '24 6 6 5 0'};
  count = zeros (1, 9);
  for i = 1:9
    row = design (text, stated{i, 1});
    count(i) = row(1);
    show ([stated{i, 1} ': gates, inverters, flip-flops, depth, memory bits'], row, stated{i, 2});
  end
  show ('gates for one more position', diff (count(1:3)), '246 233');
  show ('gates of the parts, two label sequences', sum (count(4:9)) + count(9), 851);
end

function v = every (text, name)
  hits = regexp (text, ['"' name '": (\d+)'], 'tokens');
  v = cellfun (@(h) str2double (h{1}), hits);
end

function bench (folder)
  text = fileread (fullfile (folder, 'bench.json'));
  text = text(index (text, '"totals"'):end);
  middle = index (text, '"faults"');
  faults = text(middle:end);
  text = text(1:middle - 1);
  syndromes = every (text, 'syndromes');
  show ('bench: syndromes', syndromes(3), 2048);
  show ('bench: words for p = 1 to 4', every (text, 'words'), '3003 3003 3003 3003');
  show ('bench: clocks', every (text, 'clocks'), '142437 142609 143501 141972');
  show ('bench: disagreements', sum (every (text, 'wrong_\w+')), 0);
  stated = {'failing', '1302 885 586 501'; 'tied_place', '1970 2030 2080 2091'; ...
            'tied_winner', '0 20 110 200'; 'restored', '532 822 1051 1296'; ...
            'over_half', '57 142 7 8'};
  for i = 1:rows (stated)
    show (['bench: ' stated{i, 1}], every (text, stated{i, 1}), stated{i, 2});
  end
  count = every (faults, 'count');
  show ('bench: faults planted, faults seen', [numel(count), sum(count > 0)], '14 14');
  show ('bench: counts of the faults', count, '4230 126 444 808 5107 10574 451 1229 2712 11615 992 496 713 48');
end

folder = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch79');
label = zeros (1, 32);
for i = 0:30
  label(i + 1) = power_of (2, 30 - i);
end
cube = arrayfun (@(x) power_of (x, 3), 0:31);
column = 1024 + 32 * (0:31) + cube;
known = table_of (column, 0:31, 2048);

hand_example ();
labels_and_cases (label, cube, column, known);
examples (cube);
restored (column, known);
timing ();
simulated (folder);
gates (folder);
bench (folder);
printf ('All chapter 79 numbers reproduced.\n');
