% Reproduce every number in chapter 57 of Error Correction Coding,
% "Project: Parallel CRC Generator", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch57_project_parallel_crc_generator.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of python/ch57_project_parallel_crc_generator.py
% and prints the same lines, which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A polynomial is a whole number whose bit i is the coefficient of
% x^i, held in a double, which is exact below 2^53. A register or a word is a
% column of zeros and ones whose entry i + 1 is bit i, a generated module is a
% matrix read from its SystemVerilog text, and the matrix acts by the ordinary
% product taken modulo 2. The division runs on many columns side by side.
1;

function same (label, c, s)
  if (isnumeric (c) || islogical (c))
    c = sprintf ('%d', c);
  end
  if (isnumeric (s))
    s = sprintf ('%d', s);
  end
  printf ('  %-62s %-18s %s\n', label, c, s);
  if (! strcmp (c, s))
    printf ("MISMATCH in '%s': computed %s, the chapter states %s\n", label, c, s);
    exit (1);
  end
end

function require (label, ok)
  if (ok)
    word = 'holds';
  else
    word = 'FAILS';
  end
  printf ('  %-62s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ('\n%s\n', name);
end

function v = timesx (v, r, poly)
  v = 2 * v;
  if (v >= 2 ^ r)
    v = bitxor (v, 2 ^ r + poly);
  end
end

function out = times (a, b, r, poly)
  out = 0;
  while (b > 0)
    if (mod (b, 2))
      out = bitxor (out, a);
    end
    a = timesx (a, r, poly);
    b = floor (b / 2);
  end
end

function c = column (v, n)
  c = double (bitand (floor (v ./ 2 .^ (0:n-1)'), 1));
end

function v = number (c)
  v = sum (c(:)' .* 2 .^ (0:numel (c) - 1));
end

function n = lanes_of (w)
  n = 1;
  if (mod (w, 8) == 0)
    n = w / 8;
  end
end

function n = stages_of (w)
  n = 0;
  v = lanes_of (w) - 1;
  while (v > 0)
    v = floor (v / 2);
    n = n + 1;
  end
end

% count wire bits of the words D through the shift register, one case a column.
function S = serial (ds, S, D, count)
  g = column (ds.poly, ds.r);
  unit = ds.w / lanes_of (ds.w);
  if (ds.ref)
    S = flipud (S);
  end
  for k = 0:count-1
    if (ds.ref)
      at = k;
    else
      at = floor (k / unit) * unit + unit - 1 - mod (k, unit);
    end
    back = mod (S(ds.r, :) + D(at+1, :), 2);
    S = mod ([zeros(1, columns (S)); S(1:ds.r-1, :)] + g * back, 2);
  end
  if (ds.ref)
    S = flipud (S);
  end
end

% The matrix, XOR gates and levels of one module of a generated file.
function [rows, gates, levels] = read_part (ds, part)
  here = fileparts (fileparts (mfilename ('fullpath')));
  text = fileread (fullfile (here, 'hdl', 'crc', [ds.name '.sv']));
  from = strfind (text, ['module ' ds.name '_' part ' (']);
  body = text(from:end);
  body = body(1:strfind (body, 'endmodule')(1));
  index = containers.Map ();
  inputs = 0;
  ports = regexp (body, 'input\s+logic \[(\d+):0\] (\w+)', 'tokens');
  for p = ports
    for i = 0:str2double (p{1}{1})
      inputs = inputs + 1;
      index(sprintf ('%s[%d]', p{1}{2}, i)) = inputs;
    end
  end
  value = eye (inputs);
  level = zeros (inputs, 1);
  rows = [];
  gates = 0;
  levels = 0;
  lines = regexp (body, '(?:wire|assign) (\S+) = ([^;]*);', 'tokens');
  for q = lines
    left = q{1}{1};
    stack = zeros (0, inputs);
    depth = [];
    tokens = [regexp(q{1}{2}, '[()]|[\w\[\]]+', 'match'), {')'}];
    for t = tokens
      if (strcmp (t{1}, '('))
        continue;
      end
      if (! strcmp (t{1}, ')'))
        at = index(t{1});
        stack(end+1, :) = value(at, :);
        depth(end+1) = level(at);
      elseif (numel (depth) > 1)
        stack(end-1, :) = mod (stack(end-1, :) + stack(end, :), 2);
        depth(end-1) = max (depth(end-1), depth(end)) + 1;
        stack(end, :) = [];
        depth(end) = [];
        gates = gates + 1;
      end
    end
    value(end+1, :) = stack(1, :);
    level(end+1) = depth(1);
    index(left) = size (value, 1);
    if (any (left == '['))
      rows(end+1, :) = stack(1, :);
      levels = max (levels, depth(1));
    end
  end
end

function m = load_module (ds)
  m.design = ds;
  if (numel (ds.name) > 5 && strcmp (ds.name(end-4:end), 'ahead'))
    [data, m.data_gates, m.data_levels] = read_part (ds, 'data');
    [loop, m.loop_gates, m.levels] = read_part (ds, 'loop');
    m.step = [loop(:, 1:ds.r), data];
    require ([ds.name ': output i of the loop adds q[i] once'], isequal (loop(:, ds.r+1:end), eye (ds.r)));
    m.gates = m.data_gates + m.loop_gates;
  else
    [m.step, m.gates, m.levels] = read_part (ds, 'step');
  end
  m.trims = {};
  m.trim_gates = [];
  m.trim_levels = [];
  for k = 0:stages_of (ds.w) - 1
    [t, m.trim_gates(k+1), m.trim_levels(k+1)] = read_part (ds, sprintf ('trim%d', 8 * 2 ^ k));
    m.trims{k+1} = t;
  end
end

% The words of a message of bytes, one a column, and the empty lanes of the last.
function [D, empty] = beats (m, bytes)
  size_ = lanes_of (m.design.w);
  empty = mod (-numel (bytes), size_);
  bytes = [bytes(:); zeros(empty, 1)];
  bits = mod (floor (bytes' ./ 2 .^ (0:7)'), 2);
  D = reshape (bits, m.design.w, []);
end

% The register after every beat, then after every trimming stage, then the CRC, as numbers.
function out = trace (m, D, empty)
  ds = m.design;
  s = column (ds.init, ds.r);
  if (ds.ref)
    s = flipud (s);
  end
  out = [];
  for j = 1:columns (D)
    s = mod (m.step * [s; D(:, j)], 2);
    out(end+1) = number (s);
  end
  for k = 1:numel (m.trims)
    if (bitand (floor (empty / 2 ^ (k - 1)), 1))
      s = mod (m.trims{k} * s, 2);
    end
    out(end+1) = number (s);
  end
  out(end+1) = bitxor (number (s), ds.xorout);
end

function v = crc_of (m, bytes)
  [D, empty] = beats (m, bytes);
  v = trace (m, D, empty)(end);
end

function n = flops (r, w, ahead)
  st = stages_of (w);
  n = r + sum (r + 1 + st - (0:st));
  if (ahead)
    n = n + r + 2 + st;
  end
end

function w = yesno (x)
  if (x)
    w = 'yes';
  else
    w = 'no';
  end
end

function b = hexbytes (h)
  b = hex2dec (reshape (h, 2, [])');
end

function s = bits_of (v, n)
  s = dec2bin (v, n);
end

function main ()
  lab = fileparts (fileparts (mfilename ('fullpath')));
  F32 = 2 ^ 32 - 1;
  P32 = hex2dec ('04C11DB7');
  C32 = hex2dec ('1EDC6F41');
  designs = { ...
    'crc5_token_d4', 5, 5, 0, false, 0, 4, '8, 3, 9'; ...
    'crc5_usb_d11', 5, 5, 31, true, 31, 11, '23, 5, 16'; ...
    'crc8_smbus_d16', 8, 7, 0, false, 0, 16, '44, 5, 24'; ...
    'crc8_smbus_d32', 8, 7, 0, false, 0, 32, '79, 6, 40'; ...
    'crc16_t10dif_d32', 16, hex2dec('8BB7'), 0, false, 0, 32, '142, 7, 48'; ...
    'crc32_d8', 32, P32, F32, true, F32, 8, '71, 5, 40'; ...
    'crc32_d64', 32, P32, F32, true, F32, 64, '452, 7, 96'; ...
    'crc32_d64_rows', 32, P32, F32, true, F32, 64, '937, 6, 96'; ...
    'crc32_d64_ahead', 32, P32, F32, true, F32, 64, '669, 5, 96'; ...
    'crc32c_d64', 32, C32, F32, true, F32, 64, '454, 7, 96'};

  section ('The generated files against the division, one input at a time');
  modules = struct ();
  for j = 1:rows (designs)
    ds = struct ('name', designs{j, 1}, 'r', designs{j, 2}, 'poly', designs{j, 3}, 'init', designs{j, 4}, ...
                 'ref', designs{j, 5}, 'xorout', designs{j, 6}, 'w', designs{j, 7});
    m = load_module (ds);
    same ([ds.name ': XOR gates, levels in the loop, inputs'], ...
          sprintf ('%d, %d, %d', m.gates, m.levels, ds.r + ds.w), designs{j, 8});
    cases = [zeros(ds.r + ds.w, 1), eye(ds.r + ds.w)];
    want = serial (ds, cases(1:ds.r, :), cases(ds.r+1:end, :), ds.w);
    ok = isequal (mod (m.step * cases, 2), want);
    for k = 1:numel (m.trims)
      n = 8 * 2 ^ (k - 1);
      ok = ok && isequal (serial (ds, m.trims{k}, zeros (ds.w, ds.r), n), eye (ds.r));
    end
    require ([ds.name ': right for zero and every single 1'], ok);
    modules.(ds.name) = m;
  end
  big = modules.crc32_d64;
  alone = modules.crc32_d64_rows;
  ahead = modules.crc32_d64_ahead;

  section ('The frame that opens the chapter');
  arp = [hexbytes(['ffffffffffff0050b607865a080600010800060400010050b607865ac0a86401' ...
                   'ffffffffffffc0a86402']); zeros(18, 1)];
  nine = double ('123456789')';
  same ('bytes and bits of the ARP frame', sprintf ('%d, %d', numel (arp), 8 * numel (arp)), '60, 480');
  [D, empty] = beats (big, arp);
  same ('beats of eight bytes, empty lanes in the last', sprintf ('%d, %d', columns (D), empty), '8, 4');
  path = trace (big, D, empty);
  same ('its CRC from the generated module', sprintf ('%08X', path(end)), '47ED1E58');
  bits = mod (floor (arp' ./ 2 .^ (0:7)'), 2);
  one = big.design;
  one.w = numel (bits);
  reg = serial (one, ones (32, 1), bits(:), numel (bits));
  same ('the same from zlib', sprintf ('%08X', bitxor (number (reg), F32)), '47ED1E58');
  same ('the register before trimming, inverted', sprintf ('%08X', bitxor (path(columns (D)), F32)), '3A2D2FB9');
  same ('clocks from the last beat to the CRC', 1 + stages_of (64), 4);
  record = jsondecode (fileread (fullfile (lab, 'data', 'ch57', 'crc_bench.json')));
  checks = struct ();
  for j = 1:numel (record.self_checks)
    checks.(record.self_checks(j).fault) = record.self_checks(j);
  end
  [D, empty] = beats (big, nine);
  path = trace (big, D, empty);
  slip = big.trims{3} * big.trims{1} * big.trims{1} * column (path(2), 32);
  same ('123456789 with the second stage a copy of the first', ...
        sprintf ('%08X', bitxor (number (mod (slip, 2)), F32)), '00C49E49');
  same ('the same from the record of the planted faults', checks.trim.check_value, '00C49E49');

  section ('Places in the word and in the register');
  same ('lane and place of wire bit 0, lowest bit first', 0, 0);
  same ('place of wire bit 0, highest bit first', floor (0 / 8) * 8 + 7 - mod (0, 8), 7);
  same ('place of wire bit 13, highest bit first', floor (13 / 8) * 8 + 7 - mod (13, 8), 10);

  section ('The equations of the four-bit step');
  v = 1;
  for i = 1:5
    v = timesx (v, 5, 5);
  end
  cols = {};
  for i = 1:4
    cols{i} = bits_of (v, 5);
    v = timesx (v, 5, 5);
  end
  same ('x^5 to x^8 modulo x^5 + x^2 + 1', strjoin (cols, ' '), '00101 01010 10100 01101');
  total = sum ([cols{:}] == '1') + 1;
  same ('ones in the columns and in the kept register bit', total, 10);
  same ('gates with every sum alone, merges and sums', sprintf ('%d + 4 = %d', total - 5, total - 1), '5 + 4 = 9');
  token = modules.crc5_token_d4;
  W =[column(5, 4), column(0, 4), column(8, 4)];
  path5 = trace (token, W, 0);
  same ('register after the words 0101, 0000 and 1000', ...
        strjoin (arrayfun (@(x) bits_of (x, 5), path5(1:3), 'UniformOutput', false), ' '), '10001 11101 01110');

  section ('Sharing, and the sums that wait outside the loop');
  require ('each register bit enters every sum beside one and the same data bit', ...
           isequal (alone.step(:, 1:32), alone.step(:, 33:64)) ...
           || isequal (alone.step(:, 1:32), fliplr (alone.step(:, 33:64))));
  joined = sum (sum (alone.step(:, 33:end), 2) - 1);
  same ('gates with every sum alone, sums and merges', sprintf ('%d + 32 = %d', joined, joined + 32), '905 + 32 = 937');
  same ('the same counted in the text of crc32_d64_rows', alone.gates, 937);
  same ('share of them left by the greedy pass', sprintf ('%.3f', big.gates / alone.gates), '0.482');
  same ('gates of the data sums and of the loop', ...
        sprintf ('%d + %d = %d', ahead.data_gates, ahead.loop_gates, ahead.gates), '420 + 249 = 669');
  same ('levels of the data sums and of the loop', sprintf ('%d, %d', ahead.data_levels, ahead.levels), '7, 5');
  same ('gates added by the data register, in percent', sprintf ('%.1f', 100 * (ahead.gates / big.gates - 1)), '48.0');

  section ('Trimming');
  inv32 = (2 ^ 32 + P32 - 1) / 2;
  same ('inverse of x modulo the CRC-32 polynomial', sprintf ('%08X', inv32), '82608EDB');
  same ('x times it', times (2, inv32, 32, P32), 1);
  same ('XOR gates of the three stages', ...
        sprintf ('%d + %d + %d = %d', big.trim_gates, sum (big.trim_gates)), '61 + 121 + 210 = 392');
  same ('levels of the three stages', sprintf ('%d, %d, %d', big.trim_levels), '5, 5, 6');
  same ('the same with every sum alone', ...
        sprintf ('%d + %d + %d = %d', alone.trim_gates, sum (alone.trim_gates)), '128 + 242 + 455 = 825');
  same ('register of 123456789 after two beats', sprintf ('%08X %08X', path(1:2)), '651F2550 F173E5D8');
  same ('after the three stages', sprintf ('%08X %08X %08X', path(3:5)), 'A7079AD1 0C3E319F 340BC6D9');
  same ('inverted, the CRC', sprintf ('%08X', path(6)), 'CBF43926');

  section ('Published frames through the generated text');
  up = (0:255)';
  read_command = hexbytes (['01c000000000000000000000000000001400000000000400' ...
                            '000000140000001828000000000000000200000000000000']);
  frames = { ...
    'CRC-8/SMBUS of 123456789, 16 bits a clock', 'crc8_smbus_d16', nine, 'F4'; ...
    'CRC-8/SMBUS of 123456789, 32 bits a clock', 'crc8_smbus_d32', nine, 'F4'; ...
    'CRC-16/T10-DIF of 123456789', 'crc16_t10dif_d32', nine, 'D0DB'; ...
    'CRC-16/T10-DIF of a sector counting up', 'crc16_t10dif_d32', [up; up], '4F10'; ...
    'CRC-32 of 123456789, 8 bits a clock', 'crc32_d8', nine, 'CBF43926'; ...
    'CRC-32 of 123456789, data sums ahead', 'crc32_d64_ahead', nine, 'CBF43926'; ...
    'CRC-32C of 123456789', 'crc32c_d64', nine, 'E3069283'; ...
    'CRC-32C of 32 bytes of zeros', 'crc32c_d64', zeros(32, 1), '8A9136AA'; ...
    'CRC-32C of the iSCSI read command', 'crc32c_d64', read_command, 'D9963A56'; ...
    'CRC-32C of 4,096 bytes of 00', 'crc32c_d64', zeros(4096, 1), '98F94189'; ...
    'CRC-32C of 4,096 bytes of FF', 'crc32c_d64', 255 * ones(4096, 1), '25C1FE13'; ...
    'CRC-32C of 4,096 bytes counting up', 'crc32c_d64', repmat(up, 16, 1), '9C71FE32'; ...
    'CRC-32C of 4,096 bytes counting down', 'crc32c_d64', repmat(flipud (up), 16, 1), '214941A8'};
  for j = 1:rows (frames)
    m = modules.(frames{j, 2});
    same (frames{j, 1}, dec2hex (crc_of (m, frames{j, 3}), m.design.r / 4), frames{j, 4});
  end
  tokens = {'USB SETUP token', '10101000111', '10111'; 'USB IN token', '00001110010', '01110'; ...
            'USB SOF token', '00001000111', '10100'};
  for j = 1:3
    out = trace (modules.crc5_usb_d11, double (tokens{j, 2}' == '1'), 0);
    same ([tokens{j, 1} ', check bits in the order of the wire'], fliplr (bits_of (out(end), 5)), tokens{j, 3});
  end

  section ('What the self-checks see');
  table = {'none', 'yes yes yes CBF43926'; 'term', 'no yes no CBF43926'; 'lane', 'no no no 1898913F'; ...
           'trim', 'no no no 00C49E49'; 'mask', 'yes yes no CBF43926'; 'poly', 'no no no E3069283'; ...
           'typed', 'yes no no E3069283'};
  for j = 1:rows (table)
    c = checks.(table{j, 1});
    same ([table{j, 1} ': single 1s, check value, messages'], ...
          [yesno(c.units) ' ' yesno(c.published) ' ' yesno(c.messages) ' ' c.check_value], table{j, 2});
  end

  section ('The simulation record');
  runs = record.runs;
  same ('messages of one, two and three four-bit words', 16 + 16 ^ 2 + 16 ^ 3, 4368);
  table = {'crc5_token_d4', '4368 12816 0'; 'crc5_usb_d11', '2048 2048 0'; 'crc8_smbus_d16', '1781 58667 0'; ...
           'crc8_smbus_d32', '1781 29747 0'; 'crc16_t10dif_d32', '1782 29831 0'; 'crc32_d8', '1782 116209 0'; ...
           'crc32_d64', '1782 15149 0'; 'crc32_d64_rows', '1782 15376 0'; 'crc32_d64_ahead', '1782 15258 0'; ...
           'crc32c_d64', '1787 17014 0'; 'fault_term', '1782 15149 1594'; 'fault_lane', '1782 15149 1781'; ...
           'fault_trim', '1782 15149 893'; 'fault_mask', '1782 15149 1560'; 'fault_poly', '1782 15149 1782'};
  for j = 1:rows (table)
    run = runs.(table{j, 1});
    same ([table{j, 1} ': messages, beats, wrong'], ...
          sprintf ('%d %d %d', run.messages, run.beats, run.mismatches), table{j, 2});
  end
  names = fieldnames (runs);
  ok = true;
  messages = 0;
  published = 0;
  for j = 1:numel (names)
    run = runs.(names{j});
    ok = ok && run.mismatches == run.predicted;
    if (! strncmp (names{j}, 'fault', 5))
      messages = messages + run.messages;
      published = published + run.published;
    end
  end
  require ('every count is the one predicted', ok);
  same ('messages and published values over the ten modules', sprintf ('%d, %d', messages, published), '20675, 22');

  section ('The proof record');
  proof = jsondecode (fileread (fullfile (lab, 'data', 'ch57', 'crc_formal.json')));
  names = fieldnames (proof.tasks);
  verdicts = cellfun (@(n) proof.tasks.(n).verdict, names, 'UniformOutput', false);
  same ('tasks', numel (names), 42);
  same ('passed, failed, out of time', sprintf ('%d, %d, %d', sum (strcmp (verdicts, 'PASS')), ...
        sum (strcmp (verdicts, 'FAIL')), sum (strcmp (verdicts, 'TIMEOUT'))), '34, 5, 3');
  late = names(strcmp (verdicts, 'TIMEOUT'));
  same ('out of time', strjoin (cellfun (@(n) proof.tasks.(n).design, late', 'UniformOutput', false), ' '), ...
        'crc8_smbus_d32 crc16_t10dif_d32 crc32_d64');
  same ('limit in seconds', proof.limit_seconds, 120);
  same ('cases that settle the 64-bit step', big.design.r + big.design.w, 96);

  section ('The synthesis record');
  synth = jsondecode (fileread (fullfile (lab, 'data', 'ch57', 'crc_synth.json'))).runs;
  found = containers.Map ();
  agree = true;
  for j = 1:numel (synth)
    row = synth;
    if (iscell (synth))
      row = synth{j};
    else
      row = synth(j);
    end
    key = [row.design ' ' row.part];
    if (strcmp (row.part, 'module'))
      cell_ = sprintf ('%d', row.flops);
    else
      cell_ = sprintf ('%d/%d', row.gates, row.levels);
      if (strcmp (row.part, 'step') && strcmp (row.flow, 'written') && ! strcmp (row.design, 'crc32_d64_rows'))
        agree = agree && row.gates == modules.(row.design).gates;
      end
    end
    if (isKey (found, key))
      found(key) = [found(key) ' ' cell_];
    else
      found(key) = cell_;
    end
  end
  table = {'crc5_token_d4 step', '8/3 8/3 8/3'; 'crc32_d8 step', '71/5 71/5 72/5'; ...
           'crc32_d64 step', '452/7 458/7 474/7'; 'crc32_d64_rows step', '684/6 669/6 674/6'; ...
           'crc32_d64_ahead data', '420/7 423/7 426/7'; 'crc32_d64_ahead loop', '249/5 250/5 255/5'; ...
           'crc32c_d64 step', '454/7 458/7 482/7'};
  for j = 1:rows (table)
    same ([table{j, 1} ': written, area, delay'], found(table{j, 1}), table{j, 2});
  end
  table = {'crc5_token_d4', 11; 'crc8_smbus_d16', 27; 'crc32_d8', 65; 'crc32_d64', 170; ...
           'crc32_d64_ahead', 207; 'crc32c_d64', 170};
  for j = 1:rows (table)
    ds = modules.(table{j, 1}).design;
    same ([ds.name ': flip-flops by the formula'], flops (ds.r, ds.w, j == 5), table{j, 2});
    same ([ds.name ': flip-flops in the netlist'], found([ds.name ' module']), sprintf ('%d', table{j, 2}));
  end
  require ('the written netlists have the gates of the text, sums alone excepted', agree);
  same ('gates Yosys joins in crc32_d64_rows', alone.gates - 684, 253);
  same ('share of the shared step in the best netlist of the rows', sprintf ('%.2f', 669 / 452), '1.48');

  section ('Worked examples and exercises');
  sent = '10101000111' == '1';
  sent(1:5) = ! sent(1:5);
  same ('SETUP token with the register of ones added', char (sent + '0'), '01010000111');
  powers = {};
  total = 0;
  for i = find (sent)
    v = 1;
    for k = 1:16-i
      v = timesx (v, 5, 5);
    end
    powers{end+1} = sprintf ('%d:%s', 16 - i, bits_of (v, 5));
    total = bitxor (total, v);
  end
  same ('powers of x it selects', strjoin (powers, ' '), '14:11101 12:01110 7:10100 6:01010 5:00101');
  same ('their sum, and its inverse', [bits_of(total, 5) ' ' bits_of(bitxor (total, 31), 5)], '01000 10111');
  same ('stages, clocks and flip-flops at 256 bits', ...
        sprintf ('%d, %d, %d', stages_of (256), 1 + stages_of (256), flops (32, 256, false)), '5, 6, 245');
  same ('stages, clocks and flip-flops at 128 bits', ...
        sprintf ('%d, %d, %d', stages_of (128), 1 + stages_of (128), flops (32, 128, false)), '4, 5, 207');
  same ('flip-flops left at 64 bits with full beats only, saved', ...
        sprintf ('%d, %d', 32 + 33, flops (32, 64, false) - 65), '65, 105');
  inverse = (2 ^ 8 + 7 - 1) / 2;
  same ('inverse of x modulo x^8 + x^2 + x + 1', sprintf ('%02X', inverse), '83');
  v = 1;
  for i = 1:8
    v = times (v, inverse, 8, 7);
  end
  same ('its eighth power, and that times x^8', sprintf ('%02X, %02X', v, times (v, 7, 8, 7)), 'D9, 01');
  bits = mod (floor (nine' ./ 2 .^ (0:7)'), 2);
  arc = struct ('r', 16, 'poly', hex2dec ('8005'), 'ref', true, 'w', 72);
  same ('CRC-16/ARC of 123456789', sprintf ('%04X', number (serial (arc, zeros (16, 1), bits(:), 72))), 'BB3D');
  printf ('\nAll chapter 57 numbers reproduced.\n');
end

main ();
