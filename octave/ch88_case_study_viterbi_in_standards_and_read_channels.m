% Reproduce the numbers in chapter 88 of Error Correction Coding, "Case Study: Viterbi in Standards and
% Read Channels".
%
%   octave --no-window-system --norc --quiet octave/ch88_case_study_viterbi_in_standards_and_read_channels.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is the Octave twin of
% python/ch88_case_study_viterbi_in_standards_and_read_channels.py and prints the same lines, which
% tools/compare-routes.sh checks. It reads the stated values and the records of ch88_simulation.py from
% data/ch88/.
%
% A state is a number of m bits, newest bit first, and column s + 1 of a table belongs to state s. A
% puncturing pattern is a matrix of zeros and ones with one row for each generator.

1;

function show (label, value)
  global STATED USED
  stated = 'not stated';
  if (isKey (STATED, label))
    stated = STATED(label);
  end
  USED{end+1} = label;
  if (strcmp (value, stated))
    printf ('%s: %s (chapter: %s) ok\n', label, value, stated);
  else
    printf ('%s: %s (chapter: %s) DIFFERS\n', label, value, stated);
    exit (1);
  end
end

function check (good, message)
  if (! good)
    printf ('%s\n', message);
    exit (1);
  end
end

function name = data_file (file)
  here = fileparts (mfilename ('fullpath'));
  name = fullfile (here, '..', 'data', 'ch88', file);
end

function read_stated ()
  global STATED USED
  STATED = containers.Map ();
  USED = {};
  rows = strsplit (fileread (data_file ('stated.txt')), "\n");
  for i = 1:numel (rows)
    row = rows{i};
    if (isempty (row) || row(1) == '#')
      continue;
    end
    cut = strfind (row, ': ')(1);
    STATED(row(1:cut-1)) = row(cut+2:end);
  end
end

function out = record (name)
  rows = strsplit (fileread (data_file ([name '.txt'])), "\n");
  out = {};
  for i = 1:numel (rows)
    if (! isempty (rows{i}) && rows{i}(1) != '#')
      out{end+1} = strsplit (rows{i}, ' ');
    end
  end
end

function s = listed (form, values)
  s = strjoin (arrayfun (@(v) sprintf (form, v), values(:).', 'UniformOutput', false), ' ');
end

function s = digits (bits)
  s = char (bits(:).' + '0');
end

function q = q_function (x)
  q = erfc (x / sqrt (2)) / 2;
end

function [rate, half] = spread (wrong, squares, blocks, bits)
  rate = wrong / bits;
  half = 1.96 * sqrt (squares - wrong * wrong / blocks) / bits;
end

function s = interval (rate, half)
  s = sprintf ('%.2e +- %.2e', rate, half);
end

function p = parity (x)
  p = zeros (size (x));
  while (any (x(:)))
    p = xor (p, mod (x, 2));
    x = floor (x / 2);
  end
  p = double (p);
end

function out = encode (message, generators, memory)
  state = 0;
  out = zeros (numel (generators), numel (message));
  for t = 1:numel (message)
    register = message(t) * 2^memory + state;
    out(:, t) = parity (bitand (register, generators(:)));
    state = floor (register / 2);
  end
end

function best = free_distance (generators, memory, rows)
  S = 2^memory;
  n = 0:S-1;
  before = [2 * mod(n, S/2); 2 * mod(n, S/2) + 1];
  register = floor (n / (S/2)) * S + before;
  ones_of = cell (1, numel (generators));
  for i = 1:numel (generators)
    ones_of{i} = parity (bitand (register, generators(i)));
  end
  period = columns (rows);
  best = Inf;
  weight = cell (1, period);
  for t = 1:period
    weight{t} = zeros (2, S);
    for i = 1:numel (generators)
      if (rows(i, t))
        weight{t} += ones_of{i};
      end
    end
  end
  for start = 1:period
    reach = Inf (1, S);
    reach(S/2 + 1) = weight{start}(1, S/2 + 1);
    step = start;
    while (min (reach) < best)
      step = mod (step, period) + 1;
      after = min (reach(before + 1) + weight{step}, [], 1);
      best = min (best, after(1));
      after(1) = Inf;
      reach = after;
    end
  end
end

function [names, first, second, ratios] = patterns ()
  names = {'1/2', '2/3', '3/4', '5/6', '7/8'};
  first = {'1', '10', '101', '10101', '1000101'};
  second = {'1', '11', '110', '11010', '1111010'};
  ratios = [4.5 5.0 5.5 6.0 6.4];
end

function part_wifi ()
  printf ('-- one code, two orders --\n');
  message = [1 0 1 1 0 0];
  out = encode (message, [base2dec('171', 8) base2dec('133', 8)], 6);
  show ('X from 171', digits (out(1, :)));
  show ('Y from 133', digits (out(2, :)));
  keep = [1 0 1; 1 1 0];
  dvb = [];
  wifi = [];
  for t = 1:6
    column = keep(:, mod (t - 1, 3) + 1);
    pair = out(:, t);
    dvb = [dvb; pair(column == 1)];
    pair = flipud (pair);
    wifi = [wifi; pair(flipud (column) == 1)];
  end
  show ('DVB sends', digits (dvb));
  show ('Wi-Fi sends', digits (wifi));
  show ('places that differ', listed ('%d', find (dvb != wifi)));
  bits = 16 + 8 * 1000 + 6;
  symbols = ceil (bits / 216);
  show ('bits before the padding', sprintf ('%d', bits));
  show ('OFDM symbols', sprintf ('%d', symbols));
  show ('padding', sprintf ('%d', symbols * 216 - bits));
  show ('coded bits', sprintf ('%d', symbols * 288));
  state = ones (1, 7);
  period = 0;
  do
    state = [xor(state(7), state(4)), state(1:6)];
    period++;
  until (all (state))
  show ('scrambler period', sprintf ('%d', period));
end

function part_dvb ()
  printf ('-- the satellite table --\n');
  show ('outer code in decibels', sprintf ('%.2f', 10 * log10 (204 / 188)));
  show ('rate 3/4 with the outer code', sprintf ('%.4f', 0.75 * 188 / 204));
  show ('Mbit/s at 27.5 million symbols', sprintf ('%.2f', 2 * 27.5 * 0.75 * 188 / 204));
  [names, first, second, ratios] = patterns ();
  lines = record ('satellite');
  for i = 1:numel (lines)
    words = lines{i};
    v = str2double (words(2:end));
    name = words{1};
    k = find (strcmp (names, name));
    d = free_distance ([base2dec('171', 8) base2dec('133', 8)], 6, [first{k}; second{k}] - '0');
    show (['free distance at rate ' name], sprintf ('%d', d));
    show (['ratio left at rate ' name], sprintf ('%.2f', ratios(k) - 0.8 - 0.36));
    check (abs (ratios(k) - 1.16 - v(1)) < 1e-9 && v(2) == 8e7, 'satellite record');
    [rate, half] = spread (v(3), v(4), v(2) / 4000, v(2));
    show (['wrong bits at rate ' name], sprintf ('%d', v(3)));
    show (['error rate at rate ' name], interval (rate, half));
  end
end

function p = speech_parity (d)
  rest = 0;
  for bit = [d 0 0 0]
    rest = 2 * rest + bit;
    if (rest >= 8)
      rest = bitxor (rest, 11);
    end
  end
  p = dec2bin (bitxor (rest, 7), 3) - '0';
end

function part_speech ()
  printf ('-- the speech frame --\n');
  show ('class 1', sprintf ('%d', 50 + 132));
  show ('encoder steps', sprintf ('%d', 50 + 3 + 132 + 4));
  show ('sent bits', sprintf ('%d', 2 * 189 + 78));
  I = eye (50);
  zero = speech_parity (zeros (1, 50));
  marks = zeros (50, 3);
  for j = 1:50
    marks(j, :) = speech_parity (I(j, :));
  end
  show ('parity of the zero word', digits (zero));
  show ('parity of a one in first place', digits (marks(1, :)));
  show ('parity of a one in last place', digits (marks(50, :)));
  show ('single errors that keep the parity', sprintf ('%d', any (all (marks == zero, 2))));
  pairs = 0;
  for i = 1:49
    pairs += sum (all (marks(i+1:50, :) == marks(i, :), 2));
  end
  show ('pairs of errors that keep the parity', sprintf ('%d of %d', pairs, 50 * 49 / 2));
  place = zeros (1, 182);
  for k = 0:90
    place(2 * k + 1) = k;
    place(2 * k + 2) = 184 - k;
  end
  show ('steps of ranks 0 to 5', listed ('%d', place(1:6)));
  show ('ranks 0 to 49 fill steps', sprintf ('0 to %d and %d to %d', place(49), place(50), place(2)));
  show ('steps of ranks 180 and 181', listed ('%d', place(181:182)));
  k = 0:455;
  j = 2 * mod (49 * k, 57) + floor (mod (k, 8) / 4);
  spots = unique ([mod(k, 8)' j'], 'rows');
  show ('places filled by the interleaver', sprintf ('%d', rows (spots)));
  show ('coded bits in one of the eight blocks', sprintf ('%d', sum (spots(:, 1) == 0)));
  show ('place of coded bits 0 to 3', strtrim (sprintf ('(%d,%d) ', [mod(k(1:4), 8); j(1:4)])));
  g = [base2dec('23', 8) base2dec('33', 8)];
  show ('free distance of 23 and 33', sprintf ('%d', free_distance (g, 4, [1; 1])));
  best = 0;
  cuts = nchoosek (1:22, 3);
  for i = 1:rows (cuts)
    keep = ones (2, 11);
    keep(cuts(i, :)) = 0;
    best = max (best, free_distance (g, 4, keep));
  end
  show ('best free distance with three bits in 22 left out', sprintf ('%d', best));
  show ('free distance with the pattern used', sprintf ('%d', ...
    free_distance (g, 4, ['11111111111'; '01010111111'] - '0')));
  show ('bits left out', sprintf ('%d of %d', 24 * 3, 2 * 264));
end

function part_speech_counts ()
  printf ('-- the speech frame on the noisy channel --\n');
  first = containers.Map ();
  labels = {'ranks 0 to 49', 'ranks 50 to 181', 'ranks 182 to 259', 'all ranks'};
  sizes = [50 132 78 260];
  lines = record ('speech');
  for i = 1:numel (lines)
    words = lines{i};
    v = str2double (words);
    counts = v(4:14);
    if (v(1) == 0)
      name = sprintf ('classes at %s dB', words{2});
    else
      name = sprintf ('one protection at %s dB', words{2});
    end
    check (v(3) == 1000000 && sum (v(15:end)) == counts(7), 'speech record');
    for p = 1:4
      [rate, half] = spread (counts(2*p-1), counts(2*p), v(3), v(3) * sizes(p));
      show ([name ', ' labels{p}], interval (rate, half));
    end
    first([words{1} ' ' words{2}]) = counts(9);
    if (v(2) == 0 && v(1) == 0)
      every = counts(7);
      missed = counts(11) / counts(9);
    elseif (v(2) == 0)
      every = every / counts(7);
    end
    show ([name ', frames wrong in ranks 0 to 49'], sprintf ('%d', counts(9)));
    if (v(1) == 0)
      show ([name ', frames that fail the check'], sprintf ('%d', counts(10)));
      show ([name ', wrong frames that pass'], sprintf ('%d', counts(11)));
      show (sprintf ('uncoded error rate at %s dB', words{2}), ...
            sprintf ('%.2e', q_function (sqrt (2 * 10^(v(2) / 10)))));
    end
  end
  for ratio = {'0', '1', '2'}
    show (sprintf ('frames wrong in ranks 0 to 49, ratio at %s dB', ratio{1}), ...
          sprintf ('%.1f', first(['1 ' ratio{1}]) / first(['0 ' ratio{1}])));
  end
  show ('wrong bits of all ranks, classes over one protection at 0 dB', sprintf ('%.1f', every));
  show ('share of the wrong frames that pass at 0 dB', sprintf ('%.1f percent', 100 * missed));
end

function part_cdma ()
  printf ('-- the cellular codes --\n');
  g = @(varargin) cellfun (@(s) base2dec (s, 8), varargin);
  show ('free distance of 753 and 561', sprintf ('%d', free_distance (g ('753', '561'), 8, [1; 1])));
  show ('free distance of 557, 663 and 711', ...
        sprintf ('%d', free_distance (g ('557', '663', '711'), 8, [1; 1; 1])));
  names = {'171 and 133', '753 and 561', '557, 663 and 711'};
  values = [10/2 12/2 18/3];
  for i = 1:3
    show (['rate times free distance of ' names{i}], ...
          sprintf ('%.0f, %.2f dB', values(i), 10 * log10 (values(i))));
  end
  frames = [172 12 1 9600; 80 8 2 4800; 40 0 4 2400; 16 0 8 1200];
  for i = 1:4
    bits = frames(i, 1) + frames(i, 2) + 8;
    show (sprintf ('frame at %d bit/s', frames(i, 4)), ...
          sprintf ('%d bits, %d symbols, %d sent', bits, 2 * bits, 2 * bits * frames(i, 3)));
    show (sprintf ('cost of the tail at %d bit/s', frames(i, 4)), ...
          sprintf ('%.2f dB', 10 * log10 (bits / (bits - 8))));
  end
  show ('reverse symbols each second', sprintf ('%d', 3 * 192 * 50));
  table = containers.Map ();
  lines = record ('memory');
  for i = 1:numel (lines)
    words = lines{i};
    v = str2double (words(3:5));
    [rate, half] = spread (v(2), v(3), v(1) / 4000, v(1));
    table([words{1} ' ' words{2}]) = rate;
    show (sprintf ('%s at %s dB', words{1}, words{2}), ...
          sprintf ('%d of %d, %s', v(2), v(1), interval (rate, half)));
  end
  for name = {'753,561', '557,663,711'}
    show (sprintf ('171,133 over %s at 2.5 dB', name{1}), ...
          sprintf ('%.1f', table('171,133 2.5') / table([name{1} ' 2.5'])));
  end
end

function d = least_distance (taps)
  m = numel (taps) - 1;
  S = 3^m;
  % a state is a row of m differences, the newest first, and its number has the newest as leading digit
  n = (0:S-1)';
  states = zeros (S, m);
  for j = 1:m
    states(:, j) = mod (floor (n / 3^(m - j)), 3) - 1;
  end
  zero = (S - 1) / 2 + 1;
  isolated = zero + 3^(m - 1);
  reach = Inf (S, 1);
  reach(isolated) = taps(1)^2;
  best = Inf;
  for i = 1:S
    after = reach;
    for e = -1:1
      from = find (isfinite (reach) & n + 1 != zero);
      value = taps(1) * e + states(from, :) * taps(2:end)';
      to = (e + 1) * 3^(m - 1) + floor (n(from) / 3) + 1;
      sums = reach(from) + value.^2;
      for k = 1:numel (from)
        after(to(k)) = min (after(to(k)), sums(k));
      end
    end
    reach = after;
    best = min (best, reach(zero));
  end
  d = 4 * best;
end

function out = samples (bits, taps)
  m = numel (taps) - 1;
  level = [-ones(rows (bits), m), 2 * bits - 1];
  out = zeros (size (bits));
  for j = 0:m
    out += taps(j + 1) * level(:, m + 1 - j:end - j);
  end
end

function b = strings (n)
  b = dec2bin (0:2^n - 1, n) - '0';
end

function [low, best] = least (y, taps)
  bits = strings (numel (y));
  value = sum ((y - samples (bits, taps)).^2, 2);
  low = min (value);
  best = bits(value == low, :);
end

function part_targets ()
  printf ('-- the targets --\n');
  pulse = @(t) 1 ./ (1 + (2 * t / 2).^2);
  show ('pulse at 0 to 4 bit times', listed ('%.2f', pulse (0:4)));
  at = [1 3 4 5];
  show ('read signal at the four transitions', listed ('%.2f', [1 -1 1 -1] * pulse (at - at')));
  names = {'1 - D^2', '1 + D - D^2 - D^3', '1 + 2D - 2D^3 - D^4'};
  targets = {[1 0 -1], [1 1 -1 -1], [1 2 0 -2 -1]};
  for i = 1:3
    taps = targets{i};
    energy = sum (taps.^2);
    d = least_distance (taps);
    values = samples (strings (numel (taps)), taps);
    show (['levels of ' names{i}], listed ('%d', unique (values(:, end))));
    show (['states of ' names{i}], sprintf ('%d', 2^(numel (taps) - 1)));
    show (['squared distance of ' names{i}], sprintf ('%d, one bit gives %d', d, 4 * energy));
  end
  show ('loss of the third target', sprintf ('%.2f dB', 10 * log10 (40 / 24)));
  out = conv (targets{3}, [1 -1 1]);
  show ('response of the third target to +, -, +', listed ('%d', out));
  show ('its sum of squares', sprintf ('%d', sum (out.^2)));
  tested = 0;
  for len = 1:8
    n = (0:3^len - 1)';
    e = zeros (numel (n), len);
    for j = 1:len
      e(:, j) = mod (floor (n / 3^(j - 1)), 3) - 1;
    end
    e = e(e(:, 1) != 0 & e(:, end) != 0, :);
    zero = zeros (rows (e), 1);
    d = 4 * sum (([e zero] - [zero e]).^2, 2);
    check (all (d >= 8) && all ((d == 8) == all (e == e(:, 1), 2)), 'closed differences');
    tested += rows (e);
  end
  show ('closed differences tested for 1 - D', sprintf ('%d', tested));
end

function part_split ()
  printf ('-- the split into two trellises --\n');
  tested = ties = 0;
  for n = 1:8
    t = 0:n-1;
    for k = 1:40
      y = mod (t .* t * k + 3 * k + t, 9) - 4;
      [whole, best] = least (y, [1 0 -1]);
      [even, one] = least (y(1:2:end), [1 -1]);
      odd = 0;
      two = zeros (1, 0);
      if (n > 1)
        [odd, two] = least (y(2:2:end), [1 -1]);
      end
      joined = zeros (rows (one) * rows (two), n);
      r = 0;
      for a = 1:rows (one)
        for b = 1:rows (two)
          r++;
          joined(r, 1:2:end) = one(a, :);
          joined(r, 2:2:end) = two(b, :);
        end
      end
      check (whole == even + odd && isequal (sortrows (joined), sortrows (best)), 'split');
      tested++;
      ties += rows (best) > 1;
    end
  end
  show ('sample strings tested', sprintf ('%d', tested));
  show ('with more than one best string', sprintf ('%d', ties));
end

function [out, bits] = survivors (y)
  metric = [0 Inf];
  paths = {[], []};
  out = zeros (0, 2);
  for value = y
    new = zeros (1, 2);
    chosen = cell (1, 2);
    for bit = 0:1
      sums = [metric(1) + (value - 2 * bit)^2, metric(2) + (value - 2 * (bit - 1))^2];
      old = 1 + (sums(2) < sums(1));
      new(bit + 1) = sums(old);
      chosen{bit + 1} = [paths{old} bit];
    end
    metric = new;
    paths = chosen;
    out(end + 1, :) = metric;
  end
  bits = paths{1 + (metric(2) < metric(1))};
end

function part_detection ()
  printf ('-- ten samples --\n');
  data = [1 0 0 1 1 0 0 1 1 0];
  noisy = [1.3 0.3 -0.3 1.5 -0.8 -1.1 0.4 -1.8 1.7 0.4];
  written = data;
  for t = 3:10
    written(t) = xor (data(t), written(t - 2));
  end
  show ('written bits', digits (written));
  show ('noiseless samples', listed ('%d', samples (written, [1 0 -1])));
  alone = double (abs (noisy) > 1);
  show ('data from each sample alone', digits (alone));
  show ('samples decided wrongly', listed ('%d', find (alone != data) - 1));
  found = zeros (1, 10);
  names = {'even', 'odd'};
  for start = 1:2
    [steps, bits] = survivors (noisy(start:2:end));
    for i = 1:rows (steps)
      show (sprintf ('%s metrics after sample %d', names{start}, 2 * i + start - 3), ...
            listed ('%.2f', steps(i, :)));
    end
    found(start:2:end) = bits;
  end
  show ('bits from the two trellises', digits (found));
  [low, best] = least (noisy, [1 0 -1]);
  show ('least cost over all 1024 strings', sprintf ('%.2f', low));
  check (isequal (best, found), 'ten samples');
  show ('data from the two trellises', digits (xor (found, [0 0 found(1:8)])));
end

function at = crossing (x, p, goal)
  i = find (p(1:end-1) >= goal & p(2:end) < goal, 1);
  at = x(i) + (x(i+1) - x(i)) * (log (p(i)) - log (goal)) / (log (p(i)) - log (p(i+1)));
end

function part_response ()
  printf ('-- detection on the ideal target --\n');
  lines = record ('response');
  rates = zeros (0, 4);
  for i = 1:numel (lines)
    words = lines{i};
    v = str2double (words(2:8));
    four = strcmp (words{1}, 'four');
    names = {'1 + D - D^2 - D^3', '1 - D^2'};
    label = sprintf ('%s at %s dB', names{1 + four}, words{2});
    [p, a] = spread (v(3), v(4), v(2) / 4000, v(2));
    [r, b] = spread (v(5), v(6), v(2) / 4000, v(2));
    show ([label ', each sample alone'], sprintf ('%d of %d, %s', v(3), v(2), interval (p, a)));
    show ([label ', whole sequence'], sprintf ('%d of %d, %s', v(5), v(2), interval (r, b)));
    gamma = 10^(v(1) / 10);
    if (four)
      show ([label ', formula for each sample'], sprintf ('%.2e', ...
        1.5 * q_function (sqrt (gamma)) - q_function (3 * sqrt (gamma)) / 2));
      show ([label ', estimate for the sequence'], sprintf ('%.2e', 4 * q_function (sqrt (2 * gamma))));
      show ([label ', bits on which two and four states differ'], sprintf ('%d', v(7)));
    end
    rates(end + 1, :) = [four v(1) p r];
  end
  A = rates(rates(:, 1) == 1, :);
  B = rates(rates(:, 1) == 0, :);
  at = [crossing(A(:, 2), A(:, 3), 1e-3), crossing(A(:, 2), A(:, 4), 1e-3), ...
        crossing(B(:, 2), B(:, 3), 1e-2), crossing(B(:, 2), B(:, 4), 1e-2)];
  names = {'four alone', 'four joint', 'extended alone', 'extended joint'};
  goals = [1e-3 1e-3 1e-2 1e-2];
  for i = 1:4
    show (sprintf ('%s reaches %g at', names{i}, goals(i)), sprintf ('%.2f dB', at(i)));
  end
  show ('gain on 1 - D^2', sprintf ('%.2f dB', at(1) - at(2)));
  show ('gain on 1 + D - D^2 - D^3', sprintf ('%.2f dB', at(3) - at(4)));
  show ('gain in distance on 1 - D^2', sprintf ('%.2f dB', 10 * log10 (8 / 4)));
  show ('gain in distance on 1 + D - D^2 - D^3', sprintf ('%.2f dB', 10 * log10 (16 / 4)));
end

function main ()
  global STATED USED
  read_stated ();
  part_wifi ();
  part_dvb ();
  part_speech ();
  part_speech_counts ();
  part_cdma ();
  part_targets ();
  part_split ();
  part_detection ();
  part_response ();
  left = setdiff (keys (STATED), USED);
  if (! isempty (left))
    printf ('stated but never computed: %s\n', strjoin (left, ', '));
    exit (1);
  end
  printf ('All chapter 88 numbers reproduced.\n');
end

main ();
