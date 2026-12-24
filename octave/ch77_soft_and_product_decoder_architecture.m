% Recompute the numbers of chapter 77 of Error Correction Coding, "Soft and
% Product Decoder Architecture".
%
%     octave --no-gui --quiet octave/ch77_soft_and_product_decoder_architecture.m
%
% The twin of python/ch77_soft_and_product_decoder_architecture.py. It prints the
% same lines and stops with exit code 1 at the first number that differs from the
% text. The simulated counts, the gate counts and the totals of the bench are read
% from data/ch77/.

1;

function show (label, value, stated)
  if isnumeric (value)
    value = sprintf ('%d', value);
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

function out = list (values)
  out = strtrim (sprintf ('%d ', values));
end

function out = pick (test, yes, no)
  if test
    out = yes;
  else
    out = no;
  end
end

function k = log2_up (value)
  k = 0;
  while 2 ^ k < value
    k = k + 1;
  end
end

function s = syndrome (word)
  s = 0;
  for i = find (word)
    s = bitxor (s, i);
  end
end

function g = gray (k)
  g = bitxor (k, floor (k / 2));
end

function n = ones_in (value)
  n = sum (dec2bin (value) == '1');
end

function small_case ()
  levels = [9, 1, -10, 8, -2, -9, -10];
  hard = levels < 0;
  rel = abs (levels);
  show ('hard decision', sprintf ('%d', hard), '0010111');
  stated = {'9@1', '1@2 9@1', '1@2 9@1', '1@2 8@4', '1@2 2@5', '1@2 2@5', '1@2 2@5'};
  partial = [0, 0, 3, 3, 6, 0, 7];
  cells = zeros (0, 2);
  running = 0;
  for i = 1:7
    before = sum (cells(:, 1) <= rel(i));
    cells = [cells(1:before, :); rel(i), i; cells(before + 1:end, :)];
    cells = cells(1:min (2, rows (cells)), :);
    if hard(i)
      running = bitxor (running, i);
    end
    show (sprintf ('clock %d, cells', i), strtrim (sprintf ('%d@%d ', cells')), stated{i});
    show (sprintf ('clock %d, syndrome', i), running, partial(i));
  end
  places = cells(:, 2)';
  lines = {'00 7 7 10', '01 5 5 3', '11 0 0 3', '10 2 2 3'};
  words = '';
  for k = 0:3
    pattern = gray (k);
    word = hard;
    for j = 1:2
      if bitand (pattern, 2 ^ (j - 1))
        word(places(j)) = ! word(places(j));
      end
    end
    s = syndrome (word);
    if s
      word(s) = ! word(s);
    end
    cost = sum (rel(word != hard));
    words = [words, sprintf('%d', word), ' '];
    show (sprintf ('trial %d, pattern, syndrome, corrected place, discrepancy', k + 1), ...
          sprintf ('%s %d %d %d', dec2bin (pattern, 2), s, s, cost), lines{k + 1});
  end
  show ('candidates', strtrim (words), '0010110 0110011 0110011 0110011');
  show ('clocks, 7 to receive and 4 to test', 7 + 4, 11);
end

function d = layer (network, n)
  level = zeros (1, n);
  for e = network'
    level(e) = max (level(e)) + 1;
  end
  d = max (level);
end

function network = tournament (n, p)
  network = zeros (0, 2);
  for first = 1:p
    alive = first:n;
    while numel (alive) > 1
      half = floor (numel (alive) / 2);
      network = [network; reshape(alive(1:2 * half), 2, half)'];
      alive = alive(1:2:end);
    end
  end
end

function network = batcher_merge (lines)
  if numel (lines) == 2
    network = lines;
    return
  end
  inner = lines(2:end - 1);
  network = [batcher_merge(lines(1:2:end)); batcher_merge(lines(2:2:end)); ...
             reshape(inner, 2, numel (inner) / 2)'];
end

function network = batcher (lines)
  if numel (lines) == 1
    network = zeros (0, 2);
    return
  end
  middle = numel (lines) / 2;
  network = [batcher(lines(1:middle)); batcher(lines(middle + 1:end)); batcher_merge(lines)];
end

function network = prune (network, p)
  needed = false (1, max (network(:)));
  needed(1:p) = true;
  keep = false (rows (network), 1);
  for k = rows (network):-1:1
    if any (needed(network(k, :)))
      needed(network(k, :)) = true;
      keep(k) = true;
    end
  end
  network = network(keep, :);
end

function good = selects (network, n, p)
  x = logical (bitand ((0:2 ^ n - 1)', 0) * ones (1, n));
  for k = 1:n
    x(:, k) = bitget ((0:2 ^ n - 1)', k);
  end
  wanted = sort (x, 2);
  for e = network'
    low = x(:, e(1)) & x(:, e(2));
    x(:, e(2)) = x(:, e(1)) | x(:, e(2));
    x(:, e(1)) = low;
  end
  good = isequal (x(:, 1:p), wanted(:, 1:p));
end

function networks ()
  small = tournament (7, 2);
  show ('n = 7, p = 2, comparators and levels', list ([rows(small), layer(small, 7)]), '11 6');
  stated = {8, '22 12 19 6 18 6'; 16, '54 16 63 10 50 10'; 32, '118 20 191 15 136 15'; 64, '246 24 543 21 368 21'};
  for k = 1:4
    n = stated{k, 1};
    first = tournament (n, 4);
    full = batcher (1:n);
    cut = prune (full, 4);
    if rows (first) != sum (n - (1:4))
      disp ('the comparator formula fails');
      exit (1);
    end
    show (sprintf ('n = %d, p = 4, tournament, sorting network, its pruned form', n), ...
          list ([rows(first), layer(first, n), rows(full), layer(full, n), rows(cut), layer(cut, n)]), stated{k, 2});
  end
  good = selects (tournament (16, 4), 16, 4) && selects (prune (batcher (1:16), 4), 16, 4);
  show ('both n = 16 networks on 65536 vectors of zeros and ones', pick (good, 'pass', 'fail'), 'pass');
  levels = 0;
  for j = 1:4
    levels = levels + log2_up (129 - j);
  end
  show ('n = 128, p = 4, comparators and levels', list ([sum(128 - (1:4)), levels]), '502 28');
end

function patterns ()
  text = '';
  for k = 0:7
    text = [text, dec2bin(gray (k), 3), ' '];
  end
  show ('Gray order, p = 3', strtrim (text), '000 001 011 010 110 111 101 100');
  stated = {'4 3', '11 7', '26 15', '57 31'};
  for p = 2:5
    counting = 0;
    steps = 0;
    for k = 1:2 ^ p - 1
      counting = counting + ones_in (bitxor (k, k - 1));
      steps = steps + ones_in (bitxor (gray (k), gray (k - 1)));
    end
    show (sprintf ('p = %d, columns added in counting and in Gray order', p), list ([counting, steps]), stated{p - 1});
  end
end

function sharing ()
  stated = {1, '128 1'; 8, '16 1'; 16, '8 2'; 64, '2 8'};
  for k = 1:4
    window = ceil (128 / stated{k, 1});
    copies = 1;
    while ceil (16 / copies) > window
      copies = copies + 1;
    end
    show (sprintf ('%d values per clock, clocks per word and decoders', stated{k, 1}), list ([window, copies]), stated{k, 2});
  end
  show ('16 trials, 3 clocks of delay, 1 and 4 decoders', list ([3 + 16 - 1, 3 + 4 - 1]), '18 6');
  show ('32 trials, a word every 16 clocks, decoders for an interval of 1 and of 3', list ([ceil(32 / 16), ceil(32 * 3 / 16)]), '2 6');
end

function banks ()
  text = {};
  for i = 0:3
    text{end + 1} = list (mod (i + (0:3), 4));
  end
  show ('banks of a 4 by 4 array', strjoin (text, ' / '), '0 1 2 3 / 1 2 3 0 / 2 3 0 1 / 3 0 1 2');
  show ('column 1, address in banks 0 to 3', list (mod ((0:3) - 1, 4)), '3 0 1 2');
  n = 16;
  b = 4;
  good = true;
  seen = zeros (b, n * n / b);
  for i = 0:n - 1
    for q = 0:n / b - 1
      j = q * b + (0:b - 1);
      good = good && numel (unique (mod (i + j, b))) == b && numel (unique (mod (j + i, b))) == b;
      for one = j
        bank = mod (i + one, b) + 1;
        place = i * n / b + floor (one / b) + 1;
        seen(bank, place) = seen(bank, place) + 1;
      end
    end
  end
  good = good && all (seen(:) == 1);
  show ('16 by 16 array in 4 banks without a conflict', pick (good, 'yes', 'no'), 'yes');
  show ('multiplexers of one rotator, 8 lanes of 5 bits', 8 * log2_up (8) * 5, 120);
end

function schedule ()
  n = 128;
  lanes = 16;
  delay = 20;
  one = n * n / lanes + delay;
  total = 8 * one;
  gap = n * n / 8;
  engines = ceil (total / gap);
  memories = ceil ((2 * gap + total) / gap);
  show ('clocks of a pass, of eight passes, between blocks', list ([one, total, gap]), '1044 8352 2048');
  show ('pass engines and array memories', list ([engines, memories]), '5 7');
  show ('bits of the array memories, 5 bits a value', memories * n * n * 5, 573440);
  show ('n = 32, 32 lanes, delay 4, 6 passes, 16 arrive: pass, passes, gap, engines, memories', ...
        list ([32 + 4, 6 * 36, 1024 / 16, ceil(216 / 64), ceil((128 + 216) / 64)]), '36 216 64 4 6');
  show ('seven passes, engines and memories', list ([7 * one, ceil(7 * one / gap), ceil((2 * gap + 7 * one) / gap)]), '7308 4 6');
  show ('waiting time in percent, n = 32 and n = 128', list ([round(100 * 4 / 36), round(100 * delay / one)]), '11 2');
end

function product_trace ()
  wrong = false (7, 7);
  wrong(2, 3) = true;
  wrong(2, 6) = true;
  wrong(5, 3) = true;
  row = zeros (1, 7);
  column = zeros (1, 7);
  for k = 1:7
    row(k) = syndrome (wrong(k, :));
    column(k) = syndrome (wrong(:, k)');
  end
  show ('row syndromes', list (row), '0 5 0 0 3 0 0');
  show ('column syndromes', list (column), '0 0 7 0 0 2 0');
  flips = 0;
  for i = find (row)
    j = row(i);
    row(i) = 0;
    column(j) = bitxor (column(j), i);
    wrong(i, j) = ! wrong(i, j);
    flips = flips + 1;
  end
  show ('column syndromes after the rows', list (column), '0 0 2 0 2 2 0');
  [j, i] = find (wrong');
  show ('wrong places after the rows', strtrim (sprintf ('(%d,%d) ', [i, j]')), '(2,3) (2,5) (2,6)');
  for j = find (column)
    i = column(j);
    column(j) = 0;
    row(i) = bitxor (row(i), j);
    wrong(i, j) = ! wrong(i, j);
    flips = flips + 1;
  end
  show ('row syndromes at the end', list (row), '0 0 0 0 0 0 0');
  show ('places flipped, wrong places left', list ([flips, sum(wrong(:))]), '5 0');
  stated = {15, 7, '240 225 107'; 255, 239, '8160 65025 13'};
  for k = 1:2
    n = stated{k, 1};
    store = 2 * n * (n - stated{k, 2});
    show (sprintf ('n = %d, k = %d, syndrome bits, received bits, percent', n, stated{k, 2}), ...
          list ([store, n * n, floor((200 * store + n * n) / (2 * n * n))]), stated{k, 3});
  end
end

function staircase ()
  b1 = [1, 1; 0, 0];
  turned = b1';
  show ('transpose of the first block', sprintf ('%d%d / %d%d', turned'), '10 / 10');
  info = [0; 1];
  b2 = [info, mod(sum (turned, 2) + info, 2)];
  show ('second block', sprintf ('%d%d / %d%d', b2'), '01 / 10');
  b1(1, 2) = 1 - b1(1, 2);
  first = find (mod (sum (b1, 2), 2));
  second = find (mod (sum ([b1', b2], 2), 2));
  show ('failing rows of the first and the second pair', sprintf ('[%s] [%s]', list (first), list (second)), '[1] [2]');
  show ('syndrome of row 2, first pair, places 10 and 12', bitxor (10, 12), 6);
  values = [];
  for mask = 1:15
    value = 0;
    for k = 0:3
      if bitget (mask, k + 1)
        value = bitxor (value, 11 + k);
      end
    end
    values(end + 1) = value;
  end
  show ('columns 11 to 14 are independent', sprintf ('%s %s %s %s %d', dec2bin (11), dec2bin (12), dec2bin (13), dec2bin (14), ...
        numel (unique (values))), '1011 1100 1101 1110 15');
  m = 510;
  r = 32;
  window = 7;
  show ('staircase and product rate in ten-thousandths', ...
        list ([floor((2 * 10000 * (m - r) + m) / (2 * m)), floor((2 * 10000 * (2 * m - r) ^ 2 + (2 * m) ^ 2) / (2 * (2 * m) ^ 2))]), '9373 9382');
  show ('window of 7 blocks, received bits and syndrome bits', list ([window * m * m, window * m * r]), '1820700 114240');
  words = 8 * window * m;
  show ('component words per move, clocks per block, decoders', list ([words, m, ceil(words / m)]), '28560 510 56');
  show ('smallest stall for three corrected errors', (3 + 1) ^ 2, 16);
end

function buffers ()
  stated = {1, '7 4 4'; 2, '14 5 5'; 3, '21 6 6'; 4, '28 6 6'; 8, '56 7 7'};
  for k = 1:5
    copies = stated{k, 1};
    show (sprintf ('%d copies of 4 bits, largest sum, bits, bound', copies), ...
          list ([7 * copies, 1 + log2_up(7 * copies + 1), 4 + log2_up(copies)]), stated{k, 2});
  end
  show ('9 copies of 4 bits, bits and bound', list ([1 + log2_up(64), 4 + log2_up(9)]), '7 8');
  tests = {[7, 7, -7], '0 7'; [7, 7, -7, -1], '-1 6'};
  for k = 1:2
    copies = tests{k, 1};
    store = 0;
    for x = copies
      store = max (-7, min (7, store + x));
    end
    show (sprintf ('stored in 4 bits [%s], saturated and true', strjoin (strsplit (list (copies), ' '), ', ')), ...
          list ([store, sum(copies)]), tests{k, 2});
  end
  places = 66 * 384;
  show ('places of one buffer', places, 25344);
  show ('one block in 4, 5 and 6 bits', list ([4, 5, 6] * places), '101376 126720 152064');
  show ('eight processes in 5 and 6 bits, and the difference', list ([40, 48, 8] * places), '1013760 1216512 202752');
end

function simulated (folder)
  lines = strsplit (strtrim (fileread (fullfile (folder, 'simulation.txt'))), "\n");
  stated = {'0 0 8995 8.995 0', '4 6 9324 9.324 329 43', '4 5 9333 9.333 338 43', '4 4 10722 10.722 1727 63', ...
            '3 5 10116 10.116 1121 60', '3 4 10118 10.118 1123 60'};
  wanted = {'9 33', '783 608'};
  k = 0;
  q = 0;
  for c = 1:numel (lines)
    x = strsplit (lines{c}, ' ');
    if strcmp (x{1}, 'store')
      k = k + 1;
      v = str2double (x(2:7));
      text = sprintf ('%d %d %d %d.%03d %d', v(1), v(2), v(4), floor (v(4) / 1000), mod (v(4), 1000), v(5) - v(6));
      if k > 1
        text = sprintf ('%s %d', text, floor (sqrt (v(5) + v(6)) + 0.5));
      end
      show ('received and stored bits, wrong words, percent, more than the real sum, deviation', text, stated{k});
    end
  end
  for c = 1:numel (lines)
    x = strsplit (lines{c}, ' ');
    if strcmp (x{1}, 'pair')
      q = q + 1;
      v = str2double (x(2:7));
      show (sprintf ('%d in %d bits against %d in %d, more wrong words, ten deviations', v(1:4)), ...
            list ([v(5) - v(6), floor(10 * sqrt (v(5) + v(6)) + 0.5)]), wanted{q});
    end
  end
end

function gates (folder)
  text = fileread (fullfile (folder, 'soft_gates.json'));
  stated = {'least_reliable P=2', '122 10 17'; 'least_reliable P=4', '278 10 35'; 'least_reliable P=6', '434 10 53'; ...
            'gray_syndrome M=4', '71 7 8'; 'count_syndrome M=4', '67 6 8'; ...
            'gray_syndrome M=8', '115 7 12'; 'count_syndrome M=8', '111 6 12'; ...
            'gray_syndrome M=16', '203 7 20'; 'count_syndrome M=16', '199 6 20'; ...
            'saturating_combiner S=5', '52 14 0'; 'saturating_combiner S=6', '74 15 0'};
  for k = 1:rows (stated)
    body = regexp (text, ['"', stated{k, 1}, '": \{([^}]*)\}'], 'tokens'){1}{1};
    values = zeros (1, 3);
    names = {'two_input', 'depth', 'flip_flops'};
    for c = 1:3
      values(c) = str2double (regexp (body, ['"', names{c}, '": (\d+)'], 'tokens'){1}{1});
    end
    show ([stated{k, 1}, ', gates, levels, flip-flops'], list (values), stated{k, 2});
  end
  text = fileread (fullfile (folder, 'bench.json'));
  found = regexp (text, '"(?:sorter_clocks|pattern_clocks|combiner_cases)": (\d+)', 'tokens');
  show ('bench, sorter clocks, pattern clocks, combiner cases', strjoin (cellfun (@(c) c{1}, found, 'UniformOutput', false), ' '), '6400 8500 1024');
  found = regexp (text, '"count": (\d+)', 'tokens');
  show ('bench, faults caught', sum (cellfun (@(c) str2double (c{1}) > 0, found)), 9);
end

function main ()
  folder = fullfile (fileparts (mfilename ('fullpath')), '..', 'data', 'ch77');
  small_case ();
  networks ();
  patterns ();
  sharing ();
  banks ();
  schedule ();
  product_trace ();
  staircase ();
  buffers ();
  simulated (folder);
  gates (folder);
  disp ('All chapter 77 numbers reproduced.');
end

main ();
