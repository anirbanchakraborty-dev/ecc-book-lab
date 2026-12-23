% Reproduce every number in chapter 56 of Error Correction Coding,
% "Case Study: CRC in Links and Storage", in GNU Octave.
%
% Run it from the repository root:
%
%     octave --no-window-system --norc --quiet octave/ch56_case_study_crc_in_links_and_storage.m
%
% It needs only core Octave 7 or later, with no pkg load and no Forge
% packages. It is the Octave twin of
% python/ch56_case_study_crc_in_links_and_storage.py and prints the same lines,
% which tools/compare-routes.sh checks.
%
% Each check prints the value computed here beside the value the chapter
% states, and the program stops with exit status 1 at the first pair that
% disagrees. A generator is a whole number whose bit i is the coefficient of
% x^i, held in a double, which is exact below 2^53, and a frame is a row of
% bytes. The register that shifts right works a byte at a time from a table.
1;

function s = jn (v)
  s = strtrim (sprintf ('%d ', v));
end

function same (label, c, s)
  if (! ischar (c))
    c = jn (c);
  end
  if (! ischar (s))
    s = jn (s);
  end
  printf ('  %-66s %-16s %s\n', label, c, s);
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
  printf ('  %-66s %s\n', label, word);
  if (! ok)
    printf ("MISMATCH: '%s' does not hold\n", label);
    exit (1);
  end
end

function section (name)
  printf ("\n%s\n", name);
end

function w = width_of (g)
  w = floor (log2 (g));
end

function out = reflect (value, width)
  out = bin2dec (fliplr (dec2bin (value, width)));
end

% The register shifts right, so each byte enters least significant bit first.
function c = crc_right (data, g, init, final)
  width = width_of (g);
  poly = uint32 (reflect (g - 2 ^ width, width));
  t = uint32 (0:255);
  for k = 1:8
    odd = bitand (t, uint32 (1)) == 1;
    t = bitshift (t, -1);
    t(odd) = bitxor (t(odd), poly);
  end
  c = uint32 (init);
  for b = uint32 (data)
    c = bitxor (bitshift (c, -8), t(double (bitand (bitxor (c, b), uint32 (255))) + 1));
  end
  c = double (bitxor (c, uint32 (final)));
end

% The register shifts left, so each byte enters most significant bit first.
function c = crc_left (data, g, init, final)
  width = width_of (g);
  c = init;
  for b = data
    c = bitxor (c, b * 2 ^ (width - 8));
    for k = 1:8
      c = 2 * c;
      if (c >= 2 ^ width)
        c = bitxor (c, g);
      end
    end
  end
  c = bitxor (c, final);
end

function v = ones32 ()
  v = 4294967295;
end

function v = gen32 ()
  v = hex2dec ('104C11DB7');
end

function v = gen32c ()
  v = hex2dec ('11EDC6F41');
end

function v = gen_usb ()
  v = hex2dec ('18005');
end

function v = gen_dllp ()
  v = hex2dec ('1100B');
end

function v = gen_t10 ()
  v = hex2dec ('18BB7');
end

function c = crc32 (data)
  c = crc_right (data, gen32 (), ones32 (), ones32 ());
end

function c = crc32c (data)
  c = crc_right (data, gen32c (), ones32 (), ones32 ());
end

% The bytes of a register, least significant first, as the wire carries them.
function b = low_first (value, size)
  b = mod (floor (value ./ 256 .^ (0:size-1)), 256);
end

function b = high_first (value, size)
  b = fliplr (low_first (value, size));
end

function s = hx (data)
  s = sprintf ('%02x', data);
end

function b = unhex (s)
  s = s(s != ' ');
  b = hex2dec (reshape (s, 2, [])')';
end

function p = dllp (kind, seq)
  body = [kind, 0, floor(seq / 256), mod(seq, 256)];
  p = [body, low_first(crc_right (body, gen_dllp (), 65535, 65535), 2)];
end

% The n bits of a USB field in sending order, least significant first.
function b = bits (value, n)
  b = mod (floor (value ./ 2 .^ (0:n-1)), 2);
end

function s = str (b)
  s = char (b + '0');
end

function states = bit_crc_states (sequence, g)
  width = width_of (g);
  c = 2 ^ width - 1;
  states = zeros (1, numel (sequence));
  for i = 1:numel (sequence)
    c = bitxor (2 * c, sequence(i) * 2 ^ width);
    if (c >= 2 ^ width)
      c = bitxor (c, g);
    end
    states(i) = c;
  end
end

function s = usb_crc (sequence, g)
  width = width_of (g);
  states = bit_crc_states (sequence, g);
  s = dec2bin (2 ^ width - 1 - states(end), width);
end

function s = in_binary (states)
  s = strjoin (arrayfun (@(c) dec2bin (c, 5), states, 'UniformOutput', false), ' ');
end

function t = token (address, endpoint)
  t = [bits(address, 7), bits(endpoint, 4)];
end

function b = pid_byte (pid)
  b = pid + 16 * (15 - pid);
end

function s = syndromes (g, n)
  top = 2 ^ width_of (g);
  s = zeros (1, n);
  c = 1;
  for i = 1:n
    s(i) = c;
    c = 2 * c;
    if (c >= top)
      c = bitxor (c, g);
    end
  end
end

% The remainder of each entry of a modulo g.
function a = polymod (a, g)
  width = width_of (g);
  for k = floor (log2 (max (a))):-1:width
    hit = a >= 2 ^ k;
    a(hit) = bitxor (a(hit), g * 2 ^ (k - width));
  end
end

% The least codeword length that holds a word of weight w, for w from 2 to 5.
% Entry c + 1 of s is the syndrome of position c. A flag for the low 20 bits of
% each syndrome seen rules out most sums before the exact comparison.
function n = shortest (g, w, limit)
  s = syndromes (g, limit);
  target = bitxor (s, 1);
  if (w == 2)
    n = find (target == 0, 2)(2);
    return;
  end
  if (w == 3)
    [found, place] = ismember (target, s(1:min (limit, 2 ^ width_of (g) - 1)));
    c = 1:numel (place);
    n = find (found & place < c & place > 1, 1);
    return;
  end
  mask = 2 ^ 20 - 1;
  flag = false (1, mask + 1);
  pairs = [];
  for c = 2:limit
    seen = s(2:c-1);
    v = bitxor (seen, target(c));
    if (w == 4)
      v = v(flag(bitand (v, mask) + 1));
      hit = ! isempty (v) && any (ismember (v, seen));
    else
      hit = ! isempty (pairs) && any (ismember (v, pairs));
      pairs = [pairs, bitxor(seen, s(c))];
    end
    if (hit)
      n = c;
      return;
    end
    flag(bitand (s(c), mask) + 1) = true;
  end
end

function total = words_of_weight_three (g, n)
  s = syndromes (g, n);
  at = zeros (1, 2 ^ width_of (g));
  at(s + 1) = 1:n;
  total = 0;
  for i = 1:n-1
    total += sum (at(bitxor (s(i + 1:n), s(i)) + 1) > (i + 1:n));
  end
end

function c = internet_checksum (data)
  total = sum (data(1:2:end) * 256 + data(2:2:end));
  while (total >= 65536)
    total = mod (total, 65536) + floor (total / 65536);
  end
  c = 65535 - total;
end

function data = arp ()
  data = [unhex(['ffffffffffff 0050b607865a 0806 0001080006040001 ' ...
                 '0050b607865a c0a86401 ffffffffffff c0a86402']), zeros(1, 18)];
end

function data = read10 ()
  data = unhex (['01c00000 00000000 00000000 00000000 14000000 00000400 ' ...
                 '00000014 00000018 28000000 00000000 02000000 00000000']);
end

function data = sector ()
  data = [0:255, 0:255];
end

% The bytes at i and at j, counted from 0, change places, size at a time.
function data = swapped (data, i, j, size)
  a = i + (1:size);
  b = j + (1:size);
  data([a, b]) = data([b, a]);
end

function ethernet ()
  section ('The frame check sequence of Ethernet');
  same ('bytes covered in the shortest frame, 14 + 46', 14 + 46, 60);
  same ('bytes covered in the longest frame, 14 + 1500', 14 + 1500, 1514);
  same ('bytes of the ARP request with its padding', numel (arp ()), 60);
  fcs = crc32 (arp ());
  same ('CRC-32 of the ARP request', sprintf ('%08X', fcs), '47ED1E58');
  same ('frame check sequence on the wire, as published', hx (low_first (fcs, 4)), '581eed47');
  same ('bits of the first byte in sending order', str (bits (hex2dec ('58'), 8)), '00011010');
  whole = [arp(), low_first(fcs, 4)];
  same ('register after the whole frame, no final inversion', ...
        sprintf ('%08X', crc_right (whole, gen32 (), ones32 (), 0)), 'DEBB20E3');
  three = shortest (gen32 (), 3, 92000);
  four = shortest (gen32 (), 4, 4000);
  same ('CRC-32: most data bits at distance 5', four - 1 - 32, 2974);
  same ('CRC-32: most whole bytes at distance 5', floor ((four - 33) / 8), 371);
  same ('CRC-32: most data bits at distance 4', three - 1 - 32, 91607);
  same ('CRC-32: most whole bytes at distance 4', floor ((three - 33) / 8), 11450);
  same ('data bits in the shortest and the longest frame', [60 * 8, 1514 * 8], '480 12112');
end

function usb ()
  section ('The two CRCs of USB');
  g5 = 37;
  g16 = gen_usb ();
  names = {'SETUP, address 15, endpoint E', 'OUT, address 3A, endpoint A', 'IN, address 70, endpoint 4'};
  fields = [21, 14; 58, 10; 112, 4];
  sent = {'10101000111 10111', '01011100101 11100', '00001110010 01110'};
  for i = 1:3
    t = token (fields(i, 1), fields(i, 2));
    same ([names{i}, ': bits, then CRC-5'], [str(t), ' ', usb_crc(t, g5)], sent{i});
  end
  states = bit_crc_states (token (112, 4), g5);
  same ('register after each bit of the IN token, bits 1 to 6', in_binary (states(1:6)), ...
        '11011 10011 00011 00110 01001 10111');
  same ('register after each bit of the IN token, bits 7 to 11', in_binary (states(7:11)), ...
        '01110 11100 11101 11010 10001');
  whole = bit_crc_states ([token(112, 4), 0, 1, 1, 1, 0], g5);
  same ('register after the whole token', dec2bin (whole(end), 5), '01100');
  sof = bits (1, 11);
  same ('start of frame 001: bits, then CRC-5', [str(sof), ' ', usb_crc(sof, g5)], ...
        '10000000000 10111');
  names = {'DATA0 00 01 02 03', 'DATA1 23 45 67 89'};
  data = {'00010203', '23456789'};
  sent = {'1111011101011110', '0111000000111000'};
  for i = 1:2
    sequence = [];
    for b = unhex (data{i})
      sequence = [sequence, bits(b, 8)];
    end
    same ([names{i}, ': CRC-16'], usb_crc (sequence, g16), sent{i});
  end
  value = crc_right ([0, 1, 2, 3], g16, 65535, 65535);
  same ('the same CRC-16 as a register and as bytes', ...
        sprintf ('%04X %s', value, hx (low_first (value, 2))), '7AEF ef7a');
  same ('CRC-5: least length with three undetected errors', shortest (g5, 3, 40), 6);
  same ('CRC-5: least length with two undetected errors', shortest (g5, 2, 40), 32);
  s = syndromes (g5, 16);
  t = nchoosek (1:16, 3);
  missed = sum (bitxor (bitxor (s(t(:, 1)), s(t(:, 2))), s(t(:, 3))) == 0);
  same ('three-bit patterns missed in a 16-bit token, of all', [missed, rows(t)], '19 560');
  same ('CRC-16: least length with two undetected errors', shortest (g16, 2, 40000), 32768);
  same ('CRC-16: least length with four undetected errors', shortest (g16, 4, 100), 17);
  require ('CRC-16 has the factor x + 1', polymod (g16, 3) == 0);
  same ('data bits in 1,024 bytes', 1024 * 8, 8192);
  valid = pid_byte (0:15);
  p = nchoosek (1:16, 2);
  gap = bitxor (valid(p(:, 1)), valid(p(:, 2)));
  same ('least distance between two valid PID bytes', ...
        min (sum (dec2bin (gap, 8) == '1', 2)), 2);
  same ('DATA0 and DATA1 in sending order', ...
        [str(bits (pid_byte (3), 8)), ' ', str(bits (pid_byte (11), 8))], '11000011 11010010');
end

function pcie ()
  section ('The checks of PCI Express');
  g = gen_dllp ();
  nak = dllp (16, 5);
  ack = dllp (0, 7);
  same ('Nak for sequence number 5', hx (nak), '100000057d70');
  same ('Ack for sequence number 7', hx (ack), '00000007d420');
  same ('register after the whole Nak', sprintf ('%04X', crc_right (nak, g, 65535, 0)), '556F');
  same ('register after the whole Ack', sprintf ('%04X', crc_right (ack, g, 65535, 0)), '556F');
  same ('bits in the packet', 8 * numel (nak), 48);
  same ('least length with two undetected errors', shortest (g, 2, 70000), 65536);
  same ('least length with three undetected errors', shortest (g, 3, 1000), 470);
  same ('least length with four undetected errors', shortest (g, 4, 200), 70);
  same ('least length with five undetected errors', shortest (g, 5, 200), 17);
  s = syndromes (g, 48);
  later = zeros (1, 65536);
  five = 0;
  for k = 48:-1:3
    p = nchoosek (1:k-1, 2);
    if (k > 3)
      sums = bitxor (bitxor (s(p(:, 1)), s(p(:, 2))), s(k));
    else
      sums = bitxor (bitxor (s(1), s(2)), s(3));
    end
    five += sum (later(sums + 1));
    for b = k+1:48
      later(bitxor (s(k), s(b)) + 1) += 1;
    end
  end
  same ('five-bit patterns missed in 48 bits, of all', ...
        [five, round(prod (44:48) / 120)], '74 1712304');
  same ('sequence numbers of 12 bits', 2 ^ 12, 4096);
  turns = {[5, 1; 6, 0; 7, 1], [6, 1; 7, 1]};
  text = '';
  expected = 5;
  for i = 1:2
    for row = turns{i}'
      if (row(2) && row(1) == expected)
        expected += 1;
        text = [text, sprintf('%d+ ', row(1))];
      else
        text = [text, sprintf('%d- ', row(1))];
      end
    end
    text = [text, sprintf('(%d) ', expected - 1)];
  end
  same ('arrivals, + kept and - dropped, with the number returned', strtrim (text), ...
        '5+ 6- 7- (5) 6+ 7+ (7)');
end

function iscsi ()
  section ('The digests of iSCSI');
  g = gen32c ();
  names = {'32 bytes of 00', '32 bytes of FF', '00 to 1F', '1F to 00', 'the Read(10) command header'};
  data = {zeros(1, 32), 255 * ones(1, 32), 0:31, 31:-1:0, read10()};
  sent = {'aa36918a', '43aba862', '4e79dd46', '5cdb3f11', '563a96d9'};
  for i = 1:5
    same (['digest of ', names{i}], hx (low_first (crc32c (data{i}), 4)), sent{i});
  end
  same ('bytes in the header', numel (read10 ()), 48);
  literal = crc_left (read10 (), g, ones32 (), ones32 ());
  same ('the same header with the high bit of each byte first', sprintf ('%08x', literal), '1d9d2444');
  same ('32 bytes of 00 with the high bit of each byte first', ...
        sprintf ('%08x', crc_left (zeros (1, 32), g, ones32 (), ones32 ())), '556c8951');
  same ('remainder of header and digest, high bit first', ...
        sprintf ('%08x', crc_left ([read10(), high_first(literal, 4)], g, ones32 (), 0)), ...
        '1c2d19ed');
  right = crc_right ([read10(), low_first(crc32c (read10 ()), 4)], g, ones32 (), 0);
  same ('register of header and digest, low bit first', sprintf ('%08x', right), 'b798b438');
  same ('the same register read from its other end', sprintf ('%08x', reflect (right, 32)), ...
        '1c2d19ed');
  four = shortest (g, 4, 6000);
  require ('CRC-32C has the factor x + 1', polymod (g, 3) == 0);
  same ('CRC-32C: most data bits at distance 6', four - 1 - 32, 5243);
  same ('CRC-32C: most whole bytes at distance 6', floor ((four - 33) / 8), 655);
  same ('CRC-32C: the same in steps of four bytes', floor ((four - 33) / 32) * 4, 652);
  same ('data bits in the header and in 8,192 bytes', [48 * 8, 8192 * 8], '384 65536');
  mixed = swapped (read10 (), 32, 40, 2);
  same ('Internet checksum before and after two words change places', ...
        sprintf ('%04x %04x', internet_checksum (read10 ()), internet_checksum (mixed)), ...
        'bc13 bc13');
  same ('header digest after two words change places', hx (low_first (crc32c (mixed), 4)), ...
        '0fb28840');
end

function storage ()
  section ('The checks of a sector');
  g = gen_t10 ();
  same ('CRC-16/T10-DIF of the catalog string 123456789', ...
        sprintf ('%04X', crc_left (double ('123456789'), g, 0, 0)), 'D0DB');
  guard = crc_left (sector (), g, 0, 0);
  same ('guard of the bytes 00 to FF written twice', sprintf ('%04X', guard), '4F10');
  field = [high_first(guard, 2), 0, 0, high_first(1000, 4)];
  same ('protection information of that sector at block 1000', hx (field), '4f100000000003e8');
  same ('bytes in the sector with its field', numel (sector ()) + numel (field), 520);
  same ('guard of a sector of zeros', sprintf ('%04X', crc_left (zeros (1, 512), g, 0, 0)), '0000');
  same ('8BB7: least length with two undetected errors', shortest (g, 2, 70000), 65536);
  three = shortest (g, 3, 1000);
  same ('8BB7: least length with three undetected errors', three, 370);
  same ('8BB7: most data bits at distance 4', three - 1 - 16, 353);
  n = 4096 + 16;
  missed = words_of_weight_three (g, n);
  same ('three-bit patterns missed in a sector and its guard', missed, 186104);
  same ('one three-bit pattern in this many is missed', ...
        round (n * (n - 1) * (n - 2) / 6 / missed), 62221);
  names = {'00', 'FF', '00 to FF, repeated', 'FF to 00, repeated'};
  data = {zeros(1, 4096), 255 * ones(1, 4096), repmat(0:255, 1, 16), repmat(255:-1:0, 1, 16)};
  sent = {'98F94189', '25C1FE13', '9C71FE32', '214941A8'};
  for i = 1:4
    same (['32-bit guard of 4,096 bytes of ', names{i}], sprintf ('%08X', crc32c (data{i})), sent{i});
  end
  same ('data bits in 4,096 bytes', 4096 * 8, 32768);
end

function ends ()
  section ('What a link check cannot see');
  good = arp ();
  bad = swapped (good, 30, 31, 1);
  same ('sender address before and after a byte swap', ...
        [hx(good(29:32)), ' ', hx(bad(29:32))], 'c0a86401 c0a80164');
  same ('new frame check sequence, computed after the swap', hx (low_first (crc32 (bad), 4)), ...
        '54662fe7');
  whole = [bad, low_first(crc32 (bad), 4)];
  same ('register at the next receiver', ...
        sprintf ('%08X', crc_right (whole, gen32 (), ones32 (), 0)), 'DEBB20E3');
  same ('CRC-32C of the 28 bytes at the source and at the end', ...
        sprintf ('%08X %08X', crc32c (good(15:42)), crc32c (bad(15:42))), 'AAE58F79 0146E743');
  packet = [0, 6, 0:15];
  stored = [packet, low_first(crc32 (packet(3:end)), 4)];
  stored(10) = bitxor (stored(10), 16);
  whole = [stored, low_first(crc32 (stored), 4)];
  same ('retry buffer, one bit flipped: register of the link check', ...
        sprintf ('%08X', crc_right (whole, gen32 (), ones32 (), 0)), 'DEBB20E3');
  require ('retry buffer, one bit flipped: the end-to-end check fails', ...
           crc_right (stored(3:end), gen32 (), ones32 (), 0) != hex2dec ('DEBB20E3'));

  section ('What an address adds');
  same ('block addresses 1000 and 1001 in hexadecimal', sprintf ('%08x %08x', 1000, 1001), ...
        '000003e8 000003e9');
  same ('CRC-32C of address 1000 and the sector', ...
        sprintf ('%08X', crc32c ([high_first(1000, 4), sector()])), '785DDAF0');
  same ('CRC-32C of address 1001 and the sector', ...
        sprintf ('%08X', crc32c ([high_first(1001, 4), sector()])), '015782CB');
  require ('one changed address bit changes the CRC-32C', ...
           crc32c (high_first (1000, 4)) != crc32c (high_first (1001, 4)));
  same ('nonzero 32-bit differences that 8BB7 divides', 2 ^ 16 - 1, 65535);
  first = find (polymod (1:2 ^ 18 - 1, gen_t10 ()) == 0, 1);
  same ('the least of them', sprintf ('%X %d', first, first), '18BB7 101303');
  wrong = bitxor (1000, first);
  same ('block 1000 and the block that shares its folded guard', [1000, wrong], '1000 100447');
  same ('guards with those addresses folded in', ...
        sprintf ('%04X %04X', crc_left ([high_first(1000, 4), sector()], gen_t10 (), 0, 0), ...
                 crc_left ([high_first(wrong, 4), sector()], gen_t10 (), 0, 0)), '945A 945A');
  same ('bytes between two sectors with the same 32-bit tag, in TiB', 2 ^ 32 * 512 / 2 ^ 40, 2);
  same ('the same for blocks of 4,096 bytes', 2 ^ 32 * 4096 / 2 ^ 40, 16);
end

function exercises ()
  section ('The exercises');
  t = bits (hex2dec ('710'), 11);
  same ('start of frame 710: bits, then CRC-5', [str(t), ' ', usb_crc(t, 37)], ...
        '00001000111 10100');
  same ('Ack for sequence number 4095', hx (dllp (0, 4095)), '00000fff25a8');
  same ('most bytes of 0x741B8CD7 at distance 6', 16360 / 8, 2045);
end

ethernet ();
usb ();
pcie ();
iscsi ();
storage ();
ends ();
exercises ();
printf ("\nAll chapter 56 numbers reproduced.\n");
