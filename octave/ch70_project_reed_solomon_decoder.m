% Reproduce the numbers in chapter 70 of Error Correction Coding,
% "Project: A Reed-Solomon Decoder", in GNU Octave.
%
%     octave --no-window-system --norc --quiet octave/ch70_project_reed_solomon_decoder.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge packages. It is
% the Octave twin of python/ch70_project_reed_solomon_decoder.py and prints the same
% lines, which tools/compare-routes.sh checks. The counts that come from Verilator,
% SymbiYosys and Yosys are read from the records in data/ch70/, as in the Python script.

1;

function s = jn (v)
  if (ischar (v))
    s = v;
  elseif (iscell (v))
    s = strjoin (v(:)', ' ');
  else
    s = strtrim (sprintf ('%d ', v));
  end
end

function same (label, computed, stated)
  c = jn (computed);
  s = jn (stated);
  printf ('  %-62s %-20s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end

% ------------------------------------------------------------------ the field

function use_field (m, poly)
  % EX(i + 1) is alpha^i and LG(v + 1) is the exponent of v
  global M Q1 EX LG
  M = m;
  Q1 = 2 ^ m - 1;
  EX = zeros (1, Q1);
  LG = zeros (1, Q1 + 1);
  v = 1;
  for i = 0:Q1 - 1
    EX(i + 1) = v;
    LG(v + 1) = i;
    v = 2 * v;
    if (v > Q1)
      v = bitxor (v, poly);
    end
  end
end

function r = a (e)
  global Q1 EX
  r = EX(mod (e, Q1) + 1);
end

function r = lg (v)
  global LG
  r = LG(v + 1);
end

function r = mul (x, y)
  % element by element, for two rows of the same length or a row and a number
  r = a (lg (x) + lg (y)) .* (x != 0) .* (y != 0);
end

function s = total (v)
  s = 0;
  for x = v
    s = bitxor (s, x);
  end
end

function s = digits (v)
  s = lower (dec2hex (fliplr (v), 1))(:)';
end

% ---------------------------------------------------------------- the decoder

function seen = syndromes (word, b, t)
  % one row of registers for each symbol, highest position first
  s = zeros (1, 2 * t);
  seen = [];
  for u = fliplr (word)
    s = bitxor (mul (s, a (b + (0:2 * t - 1))), u);
    seen = [seen; s];
  end
end

function [D, TH, G, K] = solve (s, t)
  d = [s, zeros(1, t), 1];
  th = d;
  g = 1;
  k = 0;
  D = d;
  TH = th;
  G = g;
  K = k;
  for step = 1:2 * t
    up = [d(2:end), 0];
    new = bitxor (mul (up, g), mul (th, d(1)));
    if (d(1) != 0 && k >= 0)
      th = up;
      g = d(1);
      k = -k - 1;
    else
      k = k + 1;
    end
    d = new;
    D = [D; d];
    TH = [TH; th];
    G = [G; g];
    K = [K; k];
  end
end

function [rows, len, degree, zeros_] = search (d, k, n, t, b)
  % rows of position, sum of the locator and value, for n-1 down to 0
  loc = d(t+1:2*t+1);
  high = d(1:t);
  rows = [];
  for i = n - 1:-1:0
    terms = mul (loc, a (-i * (0:t)));
    odd = total (terms(2:2:end));
    up = total (mul (high, a (-i * ((0:t-1) + b + 2 * t))));
    value = 0;
    if (odd)
      value = mul (up, a (-lg (odd)));
    end
    rows = [rows; i, total(terms), value];
  end
  len = t - floor (k / 2);
  degree = max ([-1, find(loc != 0) - 1]);
  zeros_ = sum (rows(:, 2) == 0);
end

function g = groups (t, p)
  g = floor ((3 * t + p) / p);
end

function x = xors (e)
  global M
  x = sum (sum (dec2bin (a (e + (0:M-1))) == '1')) - M;
end

function r = choose (n, w)
  r = 1;
  for i = 1:w
    r = r * (n - i + 1) / i;
  end
end

function c = patterns (n, q1, t)
  c = 0;
  for w = 0:t
    c = c + choose (n, w) * q1 ^ w;
  end
end

function r = pick (list, f1, v1, f2, v2)
  for i = 1:numel (list)
    x = list(i);
    if (iscell (x))
      x = x{1};
    end
    if (strcmp (x.(f1), v1) && strcmp (x.(f2), v2))
      r = x;
    end
  end
end

function x = load_record (name)
  data = fullfile (fileparts (fileparts (mfilename ('fullpath'))), 'data', 'ch70');
  x = jsondecode (fileread (fullfile (data, name)), 'makeValidName', false);
end

% --------------------------------------------------------------- the checks

global M Q1 EX LG
bench = load_record ('rs_bench.json');
proof = load_record ('rs_formal.json');
synth = load_record ('rs_synth.json');
n = 15;
t = 2;
b = 1;

section ('The two-error word, computed here and printed by the simulation');
use_field (4, 19);
word = zeros (1, n);
word(4) = a (5);
word(11) = a (9);
steps = syndromes (word, b, t);
[D, TH, G, K] = solve (steps(end, :), t);
[rows, len, degree, nz] = search (D(end, :), K(end), n, t, b);
trace = cellfun (@(x) strsplit (strtrim (x)), bench.trace, 'UniformOutput', false);
same ('clocks compared for the syndrome registers', n, 15);
for c = 0:n - 1
  if (! strcmp (trace{c + 2}{6}, digits (steps(c + 1, :))))
    same (sprintf ('syndromes after clock %d', c), trace{c + 2}{6}, digits (steps(c + 1, :)));
  end
end
same ('syndromes after position 10', steps(5, :), '10 10 10 10');
same ('syndromes S_1 to S_4 as exponents', lg (steps(end, :)), '5 10 4 10');
c = 0;
while (! strcmp (trace{c + 1}{6}, digits (steps(end, :))))
  c = c + 1;
end
same ('clock in which the four syndromes stand', c, 15);
for r = 0:4
  got = trace{17 + r};
  same (sprintf ('solver registers in clock %d', 16 + r), ...
        [got{9} ' ' got{10} ' ' got{12} ' ' got{14}], ...
        sprintf ('%s %s %x %d', digits (D(r+1, :)), digits (TH(r+1, :)), G(r+1), K(r+1)));
end
same ('exponents of the locator times a constant', lg (D(end, 3:5)), '1 13 14');
same ('exponents of the high part', lg (D(end, 1:2)), '13 9');
same ('length L, degree and number of zeros', [len, degree, nz], '2 2 2');
found = [];
for row = rows'
  got = trace{37 - row(1)};
  zero = row(2) == 0;
  if (str2double (got{24}) != row(1) || (got{25} == '1') != zero || (zero && hex2dec (got{26}) != row(3)))
    same (sprintf ('search at position %d', row(1)), strjoin (got(24:26), ' '), ...
          sprintf ('%d %d %x', row(1), zero, row(3)));
  end
  if (zero)
    found = [found; 36 - row(1), row(1), lg(row(3))];
  end
end
same ('clock, position and exponent of the first correction', found(1, :), '26 10 9');
same ('clock, position and exponent of the second correction', found(2, :), '33 3 5');
leaving = find (cellfun (@(x) x{28} == '1', trace)) - 1;
same ('first and last clock at the output', [leaving(1), leaving(end)], '37 51');
same ('symbols other than 0 at the output', ...
      sum (cellfun (@(x) ! strcmp (x{29}, '0'), trace(leaving + 1))), 0);

section ('Clocks from the first symbol in to the first symbol out');
names = {'small7', 'small3', 'short10', 'cd32', 'byte255'};
params = [15 2 7 4 37; 15 2 3 12 45; 10 2 7 4 27; 32 2 7 4 71; 255 8 2 208 721];
for i = 1:5
  p = params(i, :);
  o = 2 * p(2) * groups (p(2), p(3));
  same ([names{i} ': solver clocks and 2n + O + 3'], [o, 2 * p(1) + o + 3], p(4:5));
  measured = [];
  for j = 1:numel (bench.runs)
    if (strcmp (bench.runs(j).decoder, names{i}) && ! strcmp (bench.runs(j).run, 'random'))
      measured(end + 1) = bench.runs(j).latency;
    end
  end
  same ([names{i} ': latency measured by the bench'], unique (measured), p(5));
end
same ('memory of the small decoder, symbols and bits', [3 * 15, 3 * 15 * 4], '45 180');
same ('memory of the byte decoder, symbols and bits', [3 * 255, 3 * 255 * 8], '765 6120');
codes = {'RS(15,11)', 'RS(255,239)'};
small_big = [2 15 3; 8 255 2];
for i = 1:2
  tt = small_big(i, 1);
  p = 1;
  while (2 * tt * groups (tt, p) + 3 > small_big(i, 2))
    p = p + 1;
  end
  same ([codes{i} ': least number of cells that keeps up'], p, small_big(i, 3));
end
same ('RS(15,11) with 2 cells: O + 3', 4 * groups (2, 2) + 3, 19);
same ('RS(255,239) with 1 cell: O + 3', 16 * groups (8, 1) + 3, 403);

section ('Words in the simulation');
same ('patterns of up to 2 errors, n = 15', patterns (15, 15, 2), 23851);
same ('patterns of up to 2 errors, n = 10', patterns (10, 15, 2), 10276);
same ('syndrome sets of the small code', 16 ^ 4, 65536);
table = {'small7', 'patterns', '23851 23851'; 'small3', 'patterns', '23851 23851'; ...
         'small7', 'syndromes', '65536 23851'; 'small3', 'syndromes', '65536 23851'; ...
         'short10', 'syndromes', '65536 10276'; 'small7', 'random', '7800 6195'; ...
         'small3', 'random', '7800 6195'; 'short10', 'random', '7800 5676'; ...
         'cd32', 'random', '7800 5410'; 'byte255', 'random', '2500 1500'; ...
         'small7', 'framing', '886 886'; 'small3', 'framing', '875 875'; ...
         'short10', 'framing', '882 882'; 'cd32', 'framing', '901 901'; ...
         'byte255', 'framing', '109 109'};
for i = 1:size (table, 1)
  r = pick (bench.runs, 'decoder', table{i, 1}, 'run', table{i, 2});
  same ([table{i, 1} ' ' table{i, 2} ': words out and words corrected'], [r.words, r.corrected], table{i, 3});
end
same ('runs', numel (bench.runs), 15);
same ('words out in all runs', sum ([bench.runs.words]), 281663);
same ('symbols out in all runs', sum ([bench.runs.symbols]), 4619040);
same ('wrong outputs in all runs', ...
      sum ([bench.runs.frame, bench.runs.mark, bench.runs.verdict, bench.runs.data]), 0);
kinds = pick (bench.runs, 'decoder', 'byte255', 'run', 'random').kinds;
same ('byte255: words of a weight, and of one kind of burst', ...
      [getfield(kinds, 'weight 0, no pause'), getfield(kinds, 'weight 16, with pauses'), ...
       getfield(kinds, 'burst beyond t, no pause')], '50 50 100');
kinds = pick (bench.runs, 'decoder', 'small7', 'run', 'random').kinds;
same ('small7: words of a weight, and of one kind of burst', ...
      [getfield(kinds, 'weight 0, no pause'), getfield(kinds, 'burst beyond t, no pause')], '300 600');
same ('small7: words refused by the random run', 7800 - 6195, 1605);

section ('Planted faults');
stated = {'patterns syndromes small3 short10 framing', 'patterns syndromes small3 short10 framing', ...
          'small3', 'short10', 'alone patterns syndromes small3 short10 framing', 'none', ...
          'syndromes short10', 'patterns syndromes small3 short10 framing', 'framing'};
for i = 1:numel (stated)
  fault = bench.faults(i);
  if (iscell (bench.faults))
    fault = bench.faults{i};
  end
  caught = fault.caught;
  if (isempty (caught))
    caught = 'none';
  end
  same (fault.name, caught, stated{i});
end

section ('Proofs');
stated = {'PASS', 'PASS', 'PASS', 'PASS', 'FAIL', 'FAIL', 'FAIL', 'PASS'};
for i = 1:numel (stated)
  task = proof.tasks(i);
  same ([task.task ', ' task.engine], task.verdict, stated{i});
end

section ('Gates');
s = 'RS(15,11)';
l = 'RS(255,239)';
table = {s, 'multiplier', '16 15 0 4'; s, 'inverter', '20 3 0 5'; s, 'syndrome', '16 26 16 4'; ...
         s, 'solver, 7 cells', '304 178 66 7'; s, 'solver, 3 cells', '271 94 92 8'; ...
         s, 'search', '129 50 47 7'; s, 'decoder, 7 cells', '765 301 198 13'; ...
         l, 'multiplier', '64 77 0 7'; l, 'inverter', '280 349 0 40'; l, 'syndrome', '272 345 128 6'; ...
         l, 'solver, 2 cells', '1029 291 450 14'; l, 'solver, 25 cells', '3760 2930 414 12'; ...
         l, 'search', '917 767 185 47'; l, 'decoder, 2 cells', '4136 1503 1082 51'};
for i = 1:size (table, 1)
  r = pick (synth.rows, 'code', table{i, 1}, 'unit', table{i, 2});
  same ([table{i, 1} ' ' table{i, 2} ': AND, XOR, flip-flops, path'], [r.AND, r.XOR, r.FF, r.depth], table{i, 3});
end
formula = {4, 19, s, 2, 1, '27 25'; 8, 285, l, 8, 0, '386 396'};
for i = 1:2
  [m, poly, name, tt, bb, stated] = formula{i, :};
  use_field (m, poly);
  synd = sum (arrayfun (@(e) xors (e) + m, bb + (0:2 * tt - 1)));
  chien = sum (arrayfun (@xors, 0:tt)) + tt * m + sum (arrayfun (@xors, (0:tt-1) + bb + 2 * tt)) + (tt - 1) * m;
  same ([name ': XOR gates of syndromes and search by formula'], [synd, chien], stated);
end
same ('2 cells of 8 bits by formula, AND and XOR', [4 * 64, 4 * 77 + 2 * 8], '256 324');
same ('25 cells of 8 bits by formula, AND and XOR', [50 * 64, 50 * 77 + 25 * 8], '3200 4050');
same ('7 cells of 4 bits by formula, AND and XOR', [14 * 16, 14 * 15 + 7 * 4], '224 238');
same ('3 cells of 4 bits by formula, AND and XOR', [6 * 16, 6 * 15 + 3 * 4], '96 102');
r2 = pick (synth.rows, 'code', l, 'unit', 'solver, 2 cells');
r25 = pick (synth.rows, 'code', l, 'unit', 'solver, 25 cells');
whole = pick (synth.rows, 'code', l, 'unit', 'decoder, 2 cells');
same ('gates of the solver with 2 and with 25 cells', [r2.AND + r2.XOR, r25.AND + r25.XOR], '1320 6690');
same ('the first as a percentage of the second', ...
      sprintf ('%.1f', 100 * (r2.AND + r2.XOR) / (r25.AND + r25.XOR)), '19.7');
same ('gates of the byte decoder', whole.AND + whole.XOR, 5639);
same ('registers of two rows of 26 bytes', 2 * 26 * 8, 416);
same ('lists of corrections of the byte decoder, bits', 2 * 8 * 16, 256);
same ('path of the inverter and the multiplier after it', 40 + 7, 47);

section ('Worked examples');
use_field (4, 19);
word = [1, a(2), a(1), zeros(1, 12)];
[D, TH, G, K] = solve (syndromes (word, b, t)(end, :), t);
[rows, len, degree, nz] = search (D(end, :), K(end), n, t, b);
same ('errors 1, a^2, a at 0, 1, 2: length, degree, zeros', [len, degree, nz], '2 1 1');
gen = 1;
for i = 1:4
  gen = bitxor ([0, gen], mul ([gen, 0], a (i)));
end
same ('exponents of the generator, x^4 first', lg (fliplr (gen)), '0 13 6 3 10');
word = [0, 0, gen(3:end), zeros(1, 10)];
[D, TH, G, K] = solve (syndromes (word, b, t)(end, :), t);
[rows, len, degree, nz] = search (D(end, :), K(end), n, t, b);
same ('errors a^6, a^13, 1 at 2, 3, 4: length, degree, zeros', [len, degree, nz], '2 2 2');
added = {};
for row = rows'
  if (row(2) == 0)
    added{end + 1} = sprintf ('%d:%d', row(1), lg (row(3)));
  end
end
same ('positions and exponents that the decoder adds', added, '1:3 0:10');
same ('share of syndrome sets accepted, small code, percent', sprintf ('%.1f', 100 * 23851 / 65536), '36.4');
same ('one accepted syndrome set in how many, RS(255,239)', round (256 ^ 16 / patterns (255, 255, 8)), 47954);
same ('clocks for 1000 words of 255 without a pause', 999 * 255 + 721 + 255, 255721);
same ('bits a second at 100 million clocks, in millions', round (100 * 8 * 239 / 255), 750);
printf ('\nAll chapter 70 numbers reproduced.\n');
