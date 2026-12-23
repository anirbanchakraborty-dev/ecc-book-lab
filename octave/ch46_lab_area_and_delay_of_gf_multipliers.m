% Reproduce every number in chapter 46 of Error Correction Coding,
% "Lab: Area and Delay of GF Multipliers", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch46_lab_area_and_delay_of_gf_multipliers.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch46_lab_area_and_delay_of_gf_multipliers.py and prints the same
% lines, which tools/compare-routes.sh checks.
%
% The chapter synthesizes the GF(2^m) library of hdl/gf/ with Yosys and ABC
% and reads the netlists. synth/synth_gf.py ran the tools and left the
% measurements in data/ch46/gf_synth.json. This script reads that record and
% checks every count, depth and price the chapter quotes from it, and
% recomputes from the definitions every hand count the chapter sets beside
% them: the gate formulas of the four multiplier forms, the greedy sharing
% pass on squarers, constant multipliers and the schoolbook reduction, the
% number of products behind each output bit and the depth bound it gives, the
% flip-flops of the digit-serial wrapper and the prices of whole netlists.
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees.
%
% A field element is a whole number whose bit k is the coefficient of x^k.
% Octave reads 0x1F as an unsigned integer type rather than a double, so the
% hexadecimal constants are written through hex2dec. Powers of x run up to
% x^62 for GF(2^32), past the 53 bits a double holds exactly, so the
% polynomial arithmetic runs in uint64, and the schoolbook reduction of
% GF(2^32), whose rows span 63 bits, is handed to the greedy pass as a
% matrix of bits rather than as whole numbers.

1;


% Printing --------------------------------------------------------------------

function s = num (v)
  s = sprintf ('%d', double (v));
end

function s = jn (v)
  s = strjoin (arrayfun (@(x) sprintf ('%d', x), double (v(:)'), 'UniformOutput', false), ' ');
end

% A decimal with at most `places` digits after the point and no trailing zeros.
function s = dec (v, places)
  if (nargin < 2)
    places = 5;
  end
  s = sprintf ('%.*f', places, v);
  if (any (s == '.'))
    s = regexprep (s, '0+$', '');
    s = regexprep (s, '\.$', '');
  end
end

function same (label, c, s)
  printf ('  %-62s %-16s %s\n', label, c, s);
  if (~strcmp (c, s))
    printf ('MISMATCH in ''%s'': computed %s, the chapter states %s\n', label, c, s);
    exit (1);
  end
end

function require (label, cond)
  if (cond)
    w = 'holds';
  else
    w = 'FAILS';
  end
  printf ('  %-62s %s\n', label, w);
  if (~cond)
    printf ('MISMATCH: ''%s'' does not hold\n', label);
    exit (1);
  end
end

function section (title)
  printf ('\n%s\n', title);
end


% Polynomials over GF(2) in uint64, one value at a time -----------------------

function d = deg64 (v)
  v = uint64 (v);
  d = -1;
  while (v > 0)
    v = bitshift (v, -1);
    d = d + 1;
  end
end

function w = weight64 (v)
  v = uint64 (v);
  w = 0;
  while (v > 0)
    w = w + double (bitand (v, uint64 (1)));
    v = bitshift (v, -1);
  end
end

function r = clmul64 (a, b)
  a = uint64 (a);
  b = uint64 (b);
  r = uint64 (0);
  j = 0;
  while (b > 0)
    if (bitand (b, uint64 (1)))
      r = bitxor (r, bitshift (a, j));
    end
    b = bitshift (b, -1);
    j = j + 1;
  end
end

function d = polymod64 (d, p)
  d = uint64 (d);
  p = uint64 (p);
  dp = deg64 (p);
  k = deg64 (d);
  while (k >= dp)
    d = bitxor (d, bitshift (p, k - dp));
    k = deg64 (d);
  end
end

function r = mulmod64 (a, b, p)
  r = polymod64 (clmul64 (a, b), p);
end

function a = polygcd64 (a, b)
  a = uint64 (a);
  b = uint64 (b);
  while (b > 0)
    [a, b] = deal (b, polymod64 (a, b));
  end
end

function v = x_to_2_to (k, p)
  v = uint64 (2);
  for i = 1:k
    v = mulmod64 (v, v, p);
  end
end

% Rabin's test of irreducibility, as in chapter 45.
function ok = rabin (p)
  n = deg64 (p);
  ok = x_to_2_to (n, p) == 2;
  for r = unique (factor (n))
    ok = ok && polygcd64 (p, bitxor (x_to_2_to (n / r, p), uint64 (2))) == 1;
  end
end

function b = bit (v, i)
  b = double (bitand (bitshift (uint64 (v), -i), uint64 (1)));
end

% x^s mod p(x).
function r = xpow (s, p)
  r = polymod64 (bitshift (uint64 (1), s), p);
end


% Hand counts, as in chapter 45 -----------------------------------------------

function x = matrix_xor (p)
  m = deg64 (p);
  x = (m - 1) * weight64 (bitand (uint64 (p), uint64 (2^m - 2))) + m * (m - 1);
end

function w = reduction_ones (p)
  m = deg64 (p);
  w = zeros (1, m - 1);
  for k = m:2 * m - 2
    w(k - m + 1) = weight64 (xpow (k, p));
  end
end

function x = school_xor (p)
  m = deg64 (p);
  x = (m - 1) * (m - 1) + sum (reduction_ones (p));
end

% XOR gates of hdl/gf/gf_mul_kara.sv as written: three half-size schoolbook
% products of n = m/2 bits, 2n half sums, n - 1 shared overlap sums,
% 4(n - 1) + 2 to assemble the product, then the reduction.
function x = kara_xor (p)
  n = deg64 (p) / 2;
  x = 3 * (n - 1)^2 + 7 * n - 3 + sum (reduction_ones (p));
end

% Rows of a linear map as a logical matrix: B(i + 1, k + 1) says whether
% input k is a term of output i.
function B = rows_from_cols (cols, m)
  B = false (m, m);
  for i = 0:m - 1
    for j = 0:m - 1
      B(i + 1, j + 1) = bit (cols(j + 1), i) == 1;
    end
  end
end

function B = square_rows (p)
  m = deg64 (p);
  cols = zeros (1, m, 'uint64');
  for j = 0:m - 1
    cols(j + 1) = xpow (2 * j, p);
  end
  B = rows_from_cols (cols, m);
end

function B = constant_rows (g, p)
  m = deg64 (p);
  cols = zeros (1, m, 'uint64');
  for j = 0:m - 1
    cols(j + 1) = mulmod64 (g, bitshift (uint64 (1), j), p);
  end
  B = rows_from_cols (cols, m);
end

% The schoolbook reduction over the unreduced bits d_0 .. d_2m-2: c_i is d_i
% plus each d_k, k >= m, whose x^k mod p(x) has a term x^i.
function B = reduction_rows (p)
  m = deg64 (p);
  B = false (m, 2 * m - 1);
  for i = 0:m - 1
    B(i + 1, i + 1) = true;
    for k = m:2 * m - 2
      B(i + 1, k + 1) = bit (xpow (k, p), i) == 1;
    end
  end
end

function c = naive_cost (B)
  c = sum (max (sum (B, 2) - 1, 0));
end

% The greedy sharing pass of GF Multiplier Architectures, on a logical matrix
% of rows: repeatedly find the pair of signals that appears together in the
% most rows and replace it by its sum in those rows, ties going to the pair
% whose first and then second signal was made earliest, then sum what is left.
function cost = greedy_cost (B)
  [nr, m] = size (B);
  R = [B, false(nr, sum (B(:)))];
  signals = m;
  made = 0;
  while (true)
    A = double (R(:, 1:signals));
    C = triu (A' * A, 1);
    best = max (C(:));
    if (best <= 1)
      break;
    end
    [s_, t_] = find (C == best);
    st = sortrows ([s_, t_]);
    s = st(1, 1);
    t = st(1, 2);
    both = R(:, s) & R(:, t);
    R(both, s) = false;
    R(both, t) = false;
    R(both, signals + 1) = true;
    signals = signals + 1;
    made = made + 1;
  end
  cost = made + sum (max (sum (R, 2) - 1, 0));
end

% XOR gates of a chain of row sums written in input order, as gf_cmul.sv and
% gf_sqr.sv write them, once gates with the same two inputs are merged: the
% distinct leading runs of two or more inputs.
function n = prefixes (B)
  keys = {};
  for i = 1:rows (B)
    ks = find (B(i, :)) - 1;
    for t = 2:numel (ks)
      keys{end + 1} = sprintf ('%d,', ks(1:t));
    end
  end
  n = numel (unique (keys));
end

function s = bitsets (B, which)
  parts = {};
  for i = which
    parts{end + 1} = ['{', strjoin(arrayfun (@(k) sprintf ('%d', k), find (B(i + 1, :)) - 1, ...
                                             'UniformOutput', false), ','), '}'];
  end
  s = strjoin (parts, ' ');
end

% For each output bit c_i of a product mod p(x), how many products a_j b_k
% land on it.
function n = terms (p)
  m = deg64 (p);
  n = zeros (1, m);
  for s = 0:2 * m - 2
    r = xpow (s, p);
    pairs = min (s, 2 * m - 2 - s) + 1;
    for i = 0:m - 1
      if (bit (r, i))
        n(i + 1) = n(i + 1) + pairs;
      end
    end
  end
end

function b = bound (p)
  b = ceil (log2 (max (terms (p))));
end

function f = flops (m, d)
  f = 3 * m + ceil (log2 (m / d + 1));
end

function s = pct (a, b)
  s = dec (100 * (1 - a / b), 1);
end


% The record ------------------------------------------------------------------

function out = db (what)
  persistent rec idx
  if (isempty (rec))
    here = fileparts (mfilename ('fullpath'));
    lab = fileparts (here);
    rec = jsondecode (fileread (fullfile (lab, 'data', 'ch46', 'gf_synth.json')));
    idx = containers.Map ();
    for i = 1:numel (rec.runs)
      if (iscell (rec.runs))
        r = rec.runs{i};
      else
        r = rec.runs(i);
      end
      g = 0;
      if (isfield (r, 'g'))
        g = hex2dec (r.g(3:end));
      end
      d = 0;
      if (isfield (r, 'd'))
        d = r.d;
      end
      idx(sprintf ('%s|%s|%s|%d|%d', r.design, r.field, r.flow, g, d)) = r;
    end
  end
  if (strcmp (what, 'rec'))
    out = rec;
  else
    out = idx;
  end
end

function r = getrun (design, field, flow, g, d)
  if (nargin < 4)
    g = 0;
  end
  if (nargin < 5)
    d = 0;
  end
  idx = db ('idx');
  r = idx(sprintf ('%s|%s|%s|%d|%d', design, field, flow, g, d));
end

function rs = allruns ()
  rs = values (db ('idx'));
end

function n = n_of (r, cell)
  n = 0;
  if (isfield (r.cells, cell))
    n = r.cells.(cell);
  end
end

function s = cells (r)
  s = sprintf ('%d/%d', n_of (r, 'AND'), n_of (r, 'XOR'));
  if (n_of (r, 'NOT'))
    s = [s, sprintf('/%d', n_of (r, 'NOT'))];
  end
end

function s = front (r)
  f = r.front;
  parts = cell (1, rows (f));
  for k = 1:rows (f)
    parts{k} = sprintf ('(%d,%d)', f(k, 1), f(k, 2));
  end
  s = strjoin (parts, ' ');
end

function x = xor_levels (r)
  f = r.front;
  x = max (f(f(:, 1) == 1, 2));
end

function t = price (r)
  pr = db ('rec').prices;
  t = 0;
  names = fieldnames (r.cells);
  for k = 1:numel (names)
    t = t + pr.(names{k}) * r.cells.(names{k});
  end
end

function t = units (r)
  u = db ('rec').abc_area;
  t = 0;
  names = fieldnames (r.cells);
  for k = 1:numel (names)
    t = t + u.(names{k}) * r.cells.(names{k});
  end
end

function [names, ms, ps] = fields ()
  names = {'gf16', 'gf32', 'aes', 'raid6', 'wide16', 'wide32'};
  ms = [4, 5, 8, 8, 16, 32];
  ps = [hex2dec('13'), hex2dec('25'), hex2dec('11B'), hex2dec('11D'), hex2dec('1100B'), hex2dec('10000008D')];
end

function g = rs528 ()
  g = [432, 290, 945, 265, 592, 391, 614, 900, 925, 656, 32, 701, 6, 904];
end

function s = joinrun (fn, design, flow)
  [names, ~, ~] = fields ();
  v = zeros (1, numel (names));
  for k = 1:numel (names)
    v(k) = fn (getrun (design, names{k}, flow));
  end
  s = jn (v);
end


% The sections of the chapter -------------------------------------------------

function check_record ()
  section ('The record, data/ch46/gf_synth.json');
  rec = db ('rec');
  rs = allruns ();
  parts = strsplit (rec.yosys, ' (');
  same ('Yosys version', parts{1}, 'Yosys 0.71+post');
  tok = regexp (rec.yosys, 'sha1 (\w+)', 'tokens');
  same ('Yosys git commit, first seven digits', tok{1}{1}(1:7), '5628c13');
  same ('netlists in the record', num (numel (rs)), '362');
  ex = 0;
  sa = 0;
  most = 0;
  priced = true;
  for k = 1:numel (rs)
    r = rs{k};
    if (strncmp (r.checked, 'all ', 4))
      ex = ex + 1;
      most = max (most, str2double (r.checked(5:end)));
    elseif (strcmp (r.checked, 'random 2048'))
      sa = sa + 1;
    end
    priced = priced && price (r) == r.transistors;
  end
  same ('netlists checked on every input', num (ex), '205');
  same ('netlists checked on 2,048 random inputs', num (sa), '157');
  require ('every netlist agreed with the field model', ex + sa == numel (rs));
  same ('most input combinations in one exhaustive check', num (most), '1048576');
  pr = rec.prices;
  same ('transistors of AND, NAND, OR, NOR', jn ([pr.AND, pr.NAND, pr.OR, pr.NOR]), '6 4 6 4');
  same ('transistors of XOR, XNOR, NOT, MUX', jn ([pr.XOR, pr.XNOR, pr.NOT, pr.MUX]), '12 12 2 12');
  same ('transistors of a D flip-flop', num (pr.DFF_P), '16');
  u = rec.abc_area;
  same ('ABC area units of NOT, AND, XOR', jn ([u.NOT, u.AND, u.XOR]), '2 4 5');
  require ('every recorded price is the sum over the netlist''s cells', priced);
end

function check_gf4 ()
  section ('A multiplier in GF(4), p(x) = x^2 + x + 1');
  p = 7;
  require ('x^2 + x + 1 is irreducible', rabin (p));
  same ('products behind c0 and c1', jn (terms (p)), '2 3');
  same ('AND and XOR gates counted by hand', jn ([deg64(p)^2, sum(terms (p) - 1)]), '4 3');
  same ('matrix and schoolbook XOR formulas', jn ([matrix_xor(p), school_xor(p)]), '3 3');
  w = getrun ('gf_mul', 'sweep2', 'written');
  a = getrun ('gf_mul', 'sweep2', 'area');
  dl = getrun ('gf_mul', 'sweep2', 'delay');
  same ('written: cells', cells (w), '4/3');
  same ('written: front', front (w), '(1,2)');
  same ('written: transistors, 4 x 6 + 3 x 12', num (w.transistors), '60');
  same ('written: ABC units, 4 x 4 + 3 x 5', num (units (w)), '31');
  same ('area flow: cells', cells (a), '9/1/10');
  same ('area flow: front', front (a), '(1,1) (4,0)');
  same ('area flow: ABC units, 9 x 4 + 1 x 5 + 10 x 2', num (units (a)), '61');
  same ('area flow: transistors', num (a.transistors), '86');
  same ('delay flow: cells and front', [cells(dl), ' ', front(dl)], '4/3 (1,2)');
  same ('schoolbook source, area flow: cells', cells (getrun ('gf_mul_school', 'sweep2', 'area')), '9/1/10');
  same ('XOR levels a tree over 3 products needs', num (bound (p)), '2');
end

function check_prices ()
  section ('Pricing a netlist');
  r = getrun ('gf_mul', 'raid6', 'price');
  same ('RAID-6 matrix, price flow: AND NAND NOR NOT XNOR XOR', ...
        jn ([n_of(r, 'AND'), n_of(r, 'NAND'), n_of(r, 'NOR'), n_of(r, 'NOT'), n_of(r, 'XNOR'), n_of(r, 'XOR')]), ...
        '44 16 4 3 64 13');
  same ('its transistors', num (price (r)), '1274');
  same ('the same design with AND and XOR only, area flow', num (getrun ('gf_mul', 'raid6', 'area').transistors), '1308');
  r = getrun ('gf_mul', 'gf16', 'price');
  same ('GF(16) matrix, price flow: AND NAND XNOR XOR', ...
        jn ([n_of(r, 'AND'), n_of(r, 'NAND'), n_of(r, 'XNOR'), n_of(r, 'XOR')]), '12 4 12 3');
  same ('its transistors', num (price (r)), '268');
  same ('RAID-6 schoolbook and Karatsuba, price flow', ...
        jn ([getrun('gf_mul_school', 'raid6', 'price').transistors, getrun('gf_mul_kara', 'raid6', 'price').transistors]), ...
        '1226 1160');
  w = getrun ('gf_mul', 'wide16', 'area');
  same ('GF(2^16) matrix form, area flow: front', front (w), '(1,8) (3,6)');
  f = w.front;
  same ('T_X / T_A at which its two paths tie', dec ((f(2, 1) - f(1, 1)) / (f(1, 2) - f(2, 2))), '1');
  s = getrun ('gf_mul_school', 'wide32', 'area');
  same ('GF(2^32) schoolbook, area flow: front', front (s), '(1,9) (3,5) (4,4)');
  rr = [0.5, 1, 2];
  st = {'5.5 5.5 6', '10 8 8', '19 13 12'};
  for j = 1:3
    v = s.front(:, 1)' + rr(j) * s.front(:, 2)';
    same (sprintf ('its three paths'' delays in T_A at T_X = %s T_A', dec (rr(j))), ...
          strjoin (arrayfun (@(x) dec (x), v, 'UniformOutput', false), ' '), st{j});
  end
  slow = arrayfun (@(r) max (s.front(:, 1) + r * s.front(:, 2)), rr);
  same ('the delay, its slowest path, at T_X = 0.5, 1, 2 T_A', ...
        strjoin (arrayfun (@(x) dec (x), slow, 'UniformOutput', false), ' '), '6 10 19');
  f = s.front;
  same ('T_X / T_A at which the path (1,9) overtakes (4,4)', dec ((f(3, 1) - f(1, 1)) / (f(1, 2) - f(3, 2))), '0.6');
  require ('the path (3,5) is the slowest at no ratio', ...
           (f(2, 1) - f(1, 1)) / (f(1, 2) - f(2, 2)) < (f(3, 1) - f(2, 1)) / (f(2, 2) - f(3, 2)));
end

function check_six ()
  section ('The multipliers in the six fields');
  st = {
    'gf_mul', 'gf16', '16/15', '16/15', '16/15', '(1,4)', '(1,3)', '(1,3)', [276, 276, 276];
    'gf_mul', 'gf32', '25/24', '25/24', '25/24', '(1,5)', '(1,4)', '(1,4)', [438, 438, 438];
    'gf_mul', 'aes', '64/77', '64/77', '64/77/6', '(1,8)', '(1,6)', '(1,6)', [1308, 1308, 1320];
    'gf_mul', 'raid6', '64/77', '64/77', '64/78/14', '(1,8)', '(1,6)', '(1,6)', [1308, 1308, 1348];
    'gf_mul', 'wide16', '256/285', '259/285/5', '256/287/28', '(1,16)', '(1,8) (3,6)', '(1,8)', [4956, 4984, 5036];
    'gf_mul', 'wide32', '1024/1085', '1024/1085', '1024/1085/52', '(1,32)', '(1,10)', '(1,8)', [19164, 19164, 19268];
    'gf_mul_school', 'gf16', '16/15', '16/15', '16/15', '(1,4)', '(1,3)', '(1,3)', [276, 276, 276];
    'gf_mul_school', 'gf32', '25/25', '25/24', '25/25/6', '(1,6)', '(1,4)', '(1,4)', [450, 438, 462];
    'gf_mul_school', 'aes', '64/78', '64/76', '64/79/3', '(1,12)', '(1,6)', '(1,5)', [1320, 1296, 1338];
    'gf_mul_school', 'raid6', '64/77', '64/72', '64/77/4', '(1,10)', '(1,6)', '(1,5)', [1308, 1248, 1316];
    'gf_mul_school', 'wide16', '256/340', '260/321/15', '256/348/12', '(1,26)', '(1,8) (3,4) (4,3)', '(1,7)', [5616, 5442, 5736];
    'gf_mul_school', 'wide32', '1024/1104', '1028/1102/19', '1024/1117/28', '(1,37)', '(1,9) (3,5) (4,4)', '(1,8)', [19392, 19430, 19604];
    'gf_mul_kara', 'gf16', '12/20', '12/19', '12/21/3', '(1,5)', '(1,4)', '(1,4)', [312, 300, 330];
    'gf_mul_kara', 'aes', '48/81', '48/73', '48/82/3', '(1,11)', '(1,6)', '(1,6)', [1260, 1164, 1278];
    'gf_mul_kara', 'raid6', '48/80', '48/73', '48/78/4', '(1,9)', '(1,6)', '(1,6)', [1248, 1164, 1232];
    'gf_mul_kara', 'wide16', '192/315', '192/286/9', '192/304/12', '(1,21)', '(1,9)', '(1,8)', [4932, 4602, 4824];
    'gf_mul_kara', 'wide32', '768/927', '772/922/35', '768/936/26', '(1,24)', '(1,10) (3,4) (4,3)', '(1,9)', [15732, 15766, 15892];
  };
  flows = {'written', 'area', 'delay'};
  [names, ms, ps] = fields ();
  for row = 1:rows (st)
    design = st{row, 1};
    field = st{row, 2};
    k = find (strcmp (names, field));
    m = ms(k);
    p = ps(k);
    tr = zeros (1, 3);
    for j = 1:3
      r = getrun (design, field, flows{j});
      same (sprintf ('%s %s %s: cells, front', design, field, flows{j}), [cells(r), ' ', front(r)], ...
            [st{row, 2 + j}, ' ', st{row, 5 + j}]);
      tr(j) = r.transistors;
      if (j == 1)
        written = cells (r);
      end
    end
    same (sprintf ('%s %s: transistors, three flows', design, field), jn (tr), jn (st{row, 9}));
    if (strcmp (design, 'gf_mul'))
      formula = matrix_xor (p);
      ands = m * m;
    elseif (strcmp (design, 'gf_mul_school'))
      formula = school_xor (p);
      ands = m * m;
    else
      formula = kara_xor (p);
      ands = 3 * m * m / 4;
    end
    require (sprintf ('%s %s: written AND/XOR is the hand count', design, field), ...
             strcmp (written, sprintf ('%d/%d', ands, formula)));
  end
  same ('fields checked on every input pair', strjoin (names(2 * ms <= 20), ' '), 'gf16 gf32 aes raid6');
end

function check_sharing ()
  section ('What synthesis shares');
  [names, ms, ps] = fields ();
  keep = true;
  for k = 1:numel (names)
    keep = keep && n_of (getrun ('gf_mul', names{k}, 'area'), 'XOR') == n_of (getrun ('gf_mul', names{k}, 'written'), 'XOR');
  end
  require ('matrix form: area flow keeps every written XOR, six fields', keep);
  xorof = @(r) n_of (r, 'XOR');
  same ('schoolbook XOR, written, six fields', joinrun (xorof, 'gf_mul_school', 'written'), '15 25 78 77 340 1104');
  same ('schoolbook XOR, area flow, six fields', joinrun (xorof, 'gf_mul_school', 'area'), '15 24 76 72 321 1102');
  rb = zeros (1, 6);
  gr = zeros (1, 6);
  for k = 1:6
    rb(k) = sum (reduction_ones (ps(k)));
    gr(k) = greedy_cost (reduction_rows (ps(k)));
  end
  same ('schoolbook reduction, row by row', jn (rb), '6 9 29 28 115 143');
  same ('schoolbook reduction, greedy sharing', jn (gr), '6 8 23 23 61 125');
  same ('product part plus greedy reduction', jn ((ms - 1).^2 + gr), '15 24 72 72 286 1086');
  same ('Karatsuba XOR, written then area flow, RAID-6', ...
        jn ([n_of(getrun ('gf_mul_kara', 'raid6', 'written'), 'XOR'), n_of(getrun ('gf_mul_kara', 'raid6', 'area'), 'XOR')]), ...
        '80 73');
  same ('AES reduction rows: x^8..x^14 mod 0x11B, ones', jn (reduction_ones (hex2dec ('11B'))), '4 4 4 4 5 4 4');
end

function check_depth ()
  section ('Depth against the hand analysis');
  [names, ms, ps] = fields ();
  stated = {'7 c1 3', '10 c2 4', '26 c3 5', '24 c3 c4 5', '94 c3 7', '122 c7 7'};
  for k = 1:6
    t = terms (ps(k));
    top = find (t == max (t)) - 1;
    which = strjoin (arrayfun (@(i) sprintf ('c%d', i), top, 'UniformOutput', false), ' ');
    same (sprintf ('%s: most products on one output bit, which bits, bound', names{k}), ...
          sprintf ('%d %s %d', max (t), which, bound (ps(k))), stated{k});
  end
  pr = hex2dec ('11D');
  on4 = [];
  for s = 0:14
    if (bit (xpow (s, pr), 4))
      on4(end + 1) = s;
    end
  end
  same ('RAID-6: powers x^s whose remainder has a term x^4', jn (on4), '4 8 9 10 14');
  same ('products a_j b_k with j + k = s, for each', jn (min (on4, 14 - on4) + 1), '5 7 6 5 1');
  same ('their sum', num (sum (min (on4, 14 - on4) + 1)), '24');
  designs = {'gf_mul', 'gf_mul_school', 'gf_mul_kara'};
  lw = zeros (1, 3);
  ld = zeros (1, 3);
  for j = 1:3
    lw(j) = xor_levels (getrun (designs{j}, 'raid6', 'written'));
    ld(j) = xor_levels (getrun (designs{j}, 'raid6', 'delay'));
  end
  same ('RAID-6, written XOR levels: matrix, schoolbook, Karatsuba', jn (lw), '8 10 9');
  same ('RAID-6, delay flow XOR levels: matrix, schoolbook, Karatsuba', jn (ld), '6 5 6');
  same ('levels saved against GF Multiplier Architectures', jn ([6, 6, 7] - ld), '0 1 1');
  best = zeros (1, 6);
  bnd = zeros (1, 6);
  for k = 1:6
    best(k) = min (xor_levels (getrun ('gf_mul', names{k}, 'delay')), xor_levels (getrun ('gf_mul_school', names{k}, 'delay')));
    bnd(k) = bound (ps(k));
  end
  same ('delay flow, better of matrix and schoolbook, six fields', jn (best), '3 4 5 5 7 8');
  same ('bound, six fields', jn (bnd), '3 4 5 5 7 7');
  same ('AES inverter, AND levels on the written and delay paths', ...
        jn ([getrun('gf_inv', 'aes', 'written').front(1, 1), getrun('gf_inv', 'aes', 'delay').front(1, 1)]), '4 4');
end

function check_karatsuba ()
  section ('Karatsuba in silicon');
  [names, ms, ~] = fields ();
  a = [];
  for k = find (mod (ms, 2) == 0)
    a(end + 1) = n_of (getrun ('gf_mul_kara', names{k}, 'written'), 'AND');
  end
  same ('AND gates, 3 m^2 / 4: gf16 aes raid6 wide16 wide32', jn (a), '12 48 48 192 768');
  same ('XOR before reduction, 3(n-1)^2 + 7n - 3, n = 4', num (3 * 9 + 7 * 4 - 3), '52');
  ta = @(d, f, fl) getrun (d, f, fl).transistors;
  same ('RAID-6 area flow transistors: matrix, school, Karatsuba', ...
        jn ([ta('gf_mul', 'raid6', 'area'), ta('gf_mul_school', 'raid6', 'area'), ta('gf_mul_kara', 'raid6', 'area')]), ...
        '1308 1248 1164');
  same ('Karatsuba below the matrix form, RAID-6 area flow, percent', ...
        pct (ta ('gf_mul_kara', 'raid6', 'area'), ta ('gf_mul', 'raid6', 'area')), '11');
  same ('GF(2^32) written transistors: matrix, Karatsuba', ...
        jn ([ta('gf_mul', 'wide32', 'written'), ta('gf_mul_kara', 'wide32', 'written')]), '19164 15732');
  same ('Karatsuba below the matrix form, GF(2^32) written, percent', ...
        pct (ta ('gf_mul_kara', 'wide32', 'written'), ta ('gf_mul', 'wide32', 'written')), '17.9');
  same ('GF(16): 4 AND fewer, 5 XOR more, transistors added', num (-4 * 6 + 5 * 12), '36');
  same ('GF(16) written: matrix, Karatsuba', ...
        jn ([ta('gf_mul', 'gf16', 'written'), ta('gf_mul_kara', 'gf16', 'written')]), '276 312');
end

function check_digit ()
  section ('Trading clocks for gates');
  sets = {'gf16', 4, hex2dec('13'), [1, 2, 4]; 'raid6', 8, hex2dec('11D'), [1, 2, 4, 8]};
  for k = 1:2
    m = sets{k, 2};
    p = sets{k, 3};
    for d = sets{k, 4}
      require (sprintf ('%s D = %d: written step is D m / D m + (2D - 1)(w - 2)', sets{k, 1}, d), ...
               strcmp (cells (getrun ('gf_mul_digit_step', sets{k, 1}, 'written', 0, d)), ...
                       sprintf ('%d/%d', d * m, d * m + (2 * d - 1) * (weight64 (p) - 2))));
    end
  end
  ds = [1, 2, 4, 8];
  c = cell (1, 4);
  f = cell (1, 4);
  ff = zeros (1, 4);
  tr = zeros (1, 4);
  for j = 1:4
    c{j} = cells (getrun ('gf_mul_digit_step', 'raid6', 'written', 0, ds(j)));
    f{j} = front (getrun ('gf_mul_digit_step', 'raid6', 'delay', 0, ds(j)));
    ff(j) = n_of (getrun ('gf_mul_digit', 'raid6', 'price', 0, ds(j)), 'DFF_P');
    tr(j) = getrun ('gf_mul_digit', 'raid6', 'price', 0, ds(j)).transistors;
  end
  same ('RAID-6 step, written AND/XOR, D = 1 2 4 8', strjoin (c, ' '), '8/11 16/25 32/53 64/109');
  same ('RAID-6 step, delay flow front, D = 1 2 4 8', strjoin (f, ' | '), '(0,2) (1,1) | (1,3) | (1,5) | (0,7) (1,6)');
  same ('RAID-6 wrapper flip-flops, D = 1 2 4 8', jn (ff), '28 27 26 25');
  ok = true;
  for k = 1:2
    for d = sets{k, 4}
      ok = ok && n_of (getrun ('gf_mul_digit', sets{k, 1}, 'price', 0, d), 'DFF_P') == flops (sets{k, 2}, d);
    end
  end
  require ('flip-flops are 3m + ceil(log2(m/D + 1)) in all seven wrappers', ok);
  same ('RAID-6 clocks per product back to back, m/D + 1', jn (8 ./ ds + 1), '9 5 3 2');
  same ('RAID-6 wrapper transistors, D = 1 2 4 8', jn (tr), '1056 1216 1628 2352');
  same ('flip-flops'' share of the D = 1 wrapper, transistors', num (28 * 16), '448');
  par = getrun ('gf_mul', 'raid6', 'price').transistors + 3 * 8 * 16;
  same ('matrix multiplier with a, b and c registered', num (par), '1658');
  same ('D = 1 below the registered parallel one, percent', pct (tr(1), par), '36.3');
  same ('transistors times clocks, D = 1 2 4 8', jn (tr .* (8 ./ ds + 1)), '9504 6080 4884 4704');
  g = zeros (1, 3);
  for j = 1:3
    g(j) = getrun ('gf_mul_digit', 'gf16', 'price', 0, ds(j)).transistors;
  end
  same ('GF(16) wrapper transistors, D = 1 2 4', jn (g), '548 622 744');
  same ('GF(16) matrix multiplier registered', num (getrun ('gf_mul', 'gf16', 'price').transistors + 3 * 4 * 16), '460');
  same ('m = 16, D = 4: flip-flops', num (flops (16, 4)), '51');
  ms = [4 8];
  sys_ff = ms .^ 2 + ms .* (ms - 1) + ms .* (ms - 1) / 2;
  same ('pipelined systolic array flip-flops, m = 4 8', jn (sys_ff), '34 148');
  dff = db ('rec').prices.DFF_P;
  same ('their transistors against the matrix multiplier as written, m = 4 8', ...
        jn ([sys_ff(1) * dff, getrun('gf_mul', 'gf16', 'written').transistors, ...
             sys_ff(2) * dff, getrun('gf_mul', 'raid6', 'written').transistors]), ...
        '544 276 2368 1308');
end

function check_small ()
  section ('Squarers, constant multipliers and the inverter');
  [names, ms, ps] = fields ();
  nv = zeros (1, 6);
  gr = zeros (1, 6);
  chain = true;
  for k = 1:6
    B = square_rows (ps(k));
    nv(k) = naive_cost (B);
    gr(k) = greedy_cost (B);
    chain = chain && n_of (getrun ('gf_sqr', names{k}, 'written'), 'XOR') == prefixes (B);
  end
  same ('squarer XOR, row by row, six fields', jn (nv), '2 3 13 12 55 57');
  flows = {'written', 'area', 'delay'};
  stated = {'2 3 13 12 55 57', '2 3 10 10 30 55', '2 3 11 11 43 54'};
  xorof = @(r) n_of (r, 'XOR');
  for j = 1:3
    same (['squarer XOR, ', flows{j}], joinrun (xorof, 'gf_sqr', flows{j}), stated{j});
  end
  same ('squarer XOR, greedy sharing', jn (gr), '2 3 10 10 26 54');
  same ('squarer NOT gates, delay flow, GF(2^16)', num (n_of (getrun ('gf_sqr', 'wide16', 'delay'), 'NOT')), '2');
  require ('written squarer XOR is the chain count in every field', chain);
  stc = {'3 3 3 3 3', '11 11 9 10 9'; '3 3 3 3 3', '11 11 10 10 10'};
  fl = {'aes', hex2dec('11B'); 'raid6', hex2dec('11D')};
  for k = 1:2
    for gi = 1:2
      g = gi + 1;
      B = constant_rows (g, fl{k, 2});
      v = naive_cost (B);
      for j = 1:3
        v(end + 1) = n_of (getrun ('gf_cmul', fl{k, 1}, flows{j}, g), 'XOR');
      end
      v(end + 1) = greedy_cost (B);
      same (sprintf ('%s x %02X: row by row, written, area, delay, greedy', fl{k, 1}, g), jn (v), stc{k, gi});
    end
  end
  same ('AES x 03, rows c0 c1 c3 c4 as input bits', bitsets (constant_rows (3, hex2dec ('11B')), [0, 1, 3, 4]), ...
        '{0,7} {0,1,7} {2,3,7} {3,4,7}');
  same ('RAID-6 x 03, rows c2 c3 c4 as input bits', bitsets (constant_rows (3, hex2dec ('11D')), [2, 3, 4]), ...
        '{1,2,7} {2,3,7} {3,4,7}');
  p = hex2dec ('409');
  gs = rs528 ();
  rb = zeros (1, 14);
  wr = zeros (1, 14);
  ar = zeros (1, 14);
  dx = zeros (1, 14);
  dn = zeros (1, 14);
  gr = zeros (1, 14);
  chain = true;
  for k = 1:14
    B = constant_rows (gs(k), p);
    rb(k) = naive_cost (B);
    wr(k) = n_of (getrun ('gf_cmul', 'rs528', 'written', gs(k)), 'XOR');
    ar(k) = n_of (getrun ('gf_cmul', 'rs528', 'area', gs(k)), 'XOR');
    dx(k) = n_of (getrun ('gf_cmul', 'rs528', 'delay', gs(k)), 'XOR');
    dn(k) = n_of (getrun ('gf_cmul', 'rs528', 'delay', gs(k)), 'NOT');
    gr(k) = greedy_cost (B);
    chain = chain && wr(k) == prefixes (B);
  end
  same ('RS(528,514), 14 constants: row by row', num (sum (rb)), '456');
  same ('written', num (sum (wr)), '402');
  require ('written is the chain count for every constant', chain);
  same ('area flow', num (sum (ar)), '304');
  same ('delay flow, XOR then NOT', jn ([sum(dx), sum(dn)]), '356 28');
  same ('greedy sharing', num (sum (gr)), '281');
  same ('constants where area flow equals greedy, is worse, is better', ...
        jn ([sum(ar == gr), sum(ar > gr), sum(ar < gr)]), '6 8 0');
  [~, k] = max (ar - gr);
  same ('widest gap between area flow and greedy: constant, area, greedy', jn ([gs(k), ar(k), gr(k)]), '925 34 28');
  k = find (gs == 432);
  same ('g = 432: row by row, written, area, greedy', jn ([rb(k), wr(k), ar(k), gr(k)]), '35 32 24 24');
  k = find (gs == 904);
  same ('g = 904: row by row, written, area, greedy', jn ([rb(k), wr(k), ar(k), gr(k)]), '60 51 26 21');
  same ('14 general multipliers in GF(2^10): AND, XOR', jn ([14 * 100, 14 * matrix_xor(p)]), '1400 1386');
  inv = {'aes', '256/399', '279/365/55', '256/437/54', '(4,51)', '(4,35)', '55 38 39', '6324 6164 6888';
         'raid6', '256/392', '280/349/68', '256/420/56', '(4,53)', '(4,36)', '57 40 40', '6240 6004 6688'};
  for k = 1:2
    rs = {getrun('gf_inv', inv{k, 1}, 'written'), getrun('gf_inv', inv{k, 1}, 'area'), getrun('gf_inv', inv{k, 1}, 'delay')};
    same ([inv{k, 1}, ' inverter cells, three flows'], strjoin (cellfun (@cells, rs, 'UniformOutput', false), ' '), ...
          strjoin (inv(k, 2:4), ' '));
    same ([inv{k, 1}, ' inverter fronts, written and delay'], [front(rs{1}), ' ', front(rs{3})], [inv{k, 5}, ' ', inv{k, 6}]);
    same ([inv{k, 1}, ' inverter levels, three flows'], jn (cellfun (@(r) r.levels, rs)), inv{k, 7});
    same ([inv{k, 1}, ' inverter transistors, three flows'], jn (cellfun (@(r) r.transistors, rs)), inv{k, 8});
  end
  same ('AES inverter area-flow front, pairs', num (rows (getrun ('gf_inv', 'aes', 'area').front)), '6');
end

function check_sweep ()
  section ('Growth with m, 2 to 32');
  ms = 2:32;
  polys = zeros (1, numel (ms));
  irr = true;
  tri = 0;
  pen = 0;
  hand = true;
  depthm = true;
  changed = [];
  costly_t = true;
  costly_u = true;
  meets = 0;
  above = [];
  abovep = [];
  below = false;
  for k = 1:numel (ms)
    m = ms(k);
    f = sprintf ('sweep%d', m);
    w = getrun ('gf_mul', f, 'written');
    a = getrun ('gf_mul', f, 'area');
    sw = getrun ('gf_mul_school', f, 'written');
    p = hex2dec (w.poly(3:end));
    polys(k) = p;
    irr = irr && rabin (p) && deg64 (p) == m;
    tri = tri + (weight64 (p) == 3);
    pen = pen + (weight64 (p) == 5);
    hand = hand && strcmp (cells (w), sprintf ('%d/%d', m * m, matrix_xor (p))) ...
                && strcmp (cells (sw), sprintf ('%d/%d', m * m, school_xor (p)));
    depthm = depthm && strcmp (front (w), sprintf ('(1,%d)', m));
    if (~strcmp (cells (a), cells (w)))
      changed(end + 1) = m;
    end
    costly_t = costly_t && a.transistors >= w.transistors;
    costly_u = costly_u && units (a) >= units (w);
    best = min (xor_levels (getrun ('gf_mul', f, 'delay')), xor_levels (getrun ('gf_mul_school', f, 'delay')));
    b = bound (p);
    below = below || best < b;
    meets = meets + (best == b);
    if (best == b + 1)
      above(end + 1) = m;
      if (weight64 (p) == 5)
        abovep(end + 1) = m;
      end
    end
  end
  require ('every sweep polynomial is irreducible', irr);
  same ('trinomials and pentanomials', jn ([tri, pen]), '23 8');
  require ('written matrix and schoolbook: m^2 AND and the hand XOR count', hand);
  require ('written matrix XOR levels are m - 1 + 1 = m', depthm);
  same ('sizes where the area flow changes the matrix form''s cells', jn (changed), '2 3 24 26 29');
  same ('m = 24: written, area flow', [cells(getrun ('gf_mul', 'sweep24', 'written')), ' ', ...
                                       cells(getrun ('gf_mul', 'sweep24', 'area'))], '576/621 582/619/8');
  require ('matrix form: area flow never cheaper in transistors', costly_t);
  require ('matrix form: area flow never cheaper in ABC units', costly_u);
  same ('m = 24: ABC units written, area flow', ...
        jn ([units(getrun ('gf_mul', 'sweep24', 'written')), units(getrun ('gf_mul', 'sweep24', 'area'))]), '5409 5439');
  require ('no delay-flow netlist goes below the bound', ~below);
  same ('sizes where the better one meets the bound', num (meets), '23');
  same ('sizes one level above it', jn (above), '13 14 16 24 26 27 31 32');
  same ('of those, sizes whose polynomial is a pentanomial', jn (abovep), '13 16 24 26 27 32');
  same ('bound at m = 2, 8, 16, 32', jn ([bound(polys(1)), bound(polys(7)), bound(polys(15)), bound(polys(31))]), '2 5 6 7');
  same ('written schoolbook XOR levels, m = 8, 16, 32', ...
        jn ([xor_levels(getrun ('gf_mul_school', 'sweep8', 'written')), xor_levels(getrun ('gf_mul_school', 'sweep16', 'written')), ...
             xor_levels(getrun ('gf_mul_school', 'sweep32', 'written'))]), '12 20 37');
  same ('XOR per AND at m = 32: matrix, schoolbook written', [dec(1085 / 1024, 2), ' ', dec(1104 / 1024, 2)], '1.06 1.08');
end


% Main ------------------------------------------------------------------------

check_record ();
check_gf4 ();
check_prices ();
check_six ();
check_sharing ();
check_depth ();
check_karatsuba ();
check_digit ();
check_small ();
check_sweep ();
printf ('\nAll chapter 46 numbers reproduced.\n');
