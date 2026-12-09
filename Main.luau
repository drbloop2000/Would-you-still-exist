--!nonstrict
--!native
--!optimize 2
const bit32 = bit32;
const calloc = buffer.create;
const printf = print;
const strlen = string.len;
const sizeof = buffer.len;
const memcpy = buffer.copy;
const memset = buffer.fill;
const fs = require("@lute/fs");
const process = require("@lute/process");
const read_stdin = function(): {[number]: string}
	const argv: {[number]: string} = process.args;
	const argc: number = #argv;
	if (argc < 3) then
		return nil :: never;
	end;
	return argv;
end;
const parse_dna = function(dna_buffer: buffer): buffer
    const dna_size_uint32: number = sizeof(dna_buffer);
    local records_buffer: buffer, count: number = calloc(dna_size_uint32 // 24 * 10 + 10), 0;
    local field: number, id: number, chromosome_int32: number, position, genotype, letters, flag = 0, 0, 0, 0, 0, 0, 0;
    for i: number = 0, dna_size_uint32 do
        const b: number = (i < dna_size_uint32 and buffer.readu8(dna_buffer, i)) or 10;
        if (b == 10) then
            if (count * 10 + 10 > sizeof(records_buffer)) then
                return error("parse_dna->records_buffer buffer overrrun!", 2); -- this shouldnt happen
            end;
            if (field == 3 and letters > 0 and letters < 3 and chromosome_int32 > 0 and chromosome_int32 < 26) then
                buffer.writeu32(records_buffer, count * 10, id);
                buffer.writeu32(records_buffer, count * 10 + 4, position);
                buffer.writeu16(records_buffer, count * 10 + 8, bit32.bor(chromosome_int32, bit32.lshift(genotype, 5), flag));
                count += 1;
            end;
            field, id, chromosome_int32, position, genotype, letters, flag = 0, 0, 0, 0, 0, 0, 0;
        elseif (field < 0 or b == 13) then
        elseif (b == 9) then
            field += 1;
        elseif (b >= 48 and b <= 57 and field < 3) then -- meow
            if (field == 0) then
                id *= 10;
                id += b - 48;
            elseif (field == 1) then
                chromosome_int32 *= 10;
                chromosome_int32 += b - 48;
            else
                position *= 10;
                position += b - 48;
            end;
        elseif (field == 0 and (b == 114 or b == 115 or b == 105)) then
            flag = (b == 105 and 0x800) or 0;
        elseif (field == 1 and (b == 88 or b == 89 or b == 77 or b == 84)) then -- X, Y, M, T
            chromosome_int32 = (b == 88 and 23) or (b == 89 and 24) or 25;
        elseif (field == 3 and (b == 45 or b == 65 or b == 67 or b == 71 or b == 84 or b == 68 or b == 73)) then -- - A C G T D I
            const a: number = (b == 45 and 0) or (b == 68 and 5) or (b == 73 and 6) or 1 + bit32.band(bit32.rshift(b, 1), 3);
            genotype += bit32.lshift(a, 3 * letters);
            letters += 1;
        else -- comment
            field = -1;
        end;
    end;
    return records_buffer;
end;
const simulation = function(dna_buffer: buffer, year_int: number): number
    const binary_buffer: buffer = buffer.fromstring("\232\7\57\0C\255\4\83\20\13\10\120\71\115\0C\255\247\82\37\85\56\58\243\42\0C\255\246\20\0\2\0\235\46\12\0A\255\16\172\161\209\171\2\162\28\0G\255\254\196\57\235\198\123\254\27\0A\255\2\102\180\16\92\z\48\104\58\0A\255\254\155\32\252\252\82\250\3\0C\255\160\118\239\20\29\7\16\103\0C\255\248\198\255\125\224\167\44\160\0T\255\235\47\25\31\25\218\180\190\0G\255\253\163\233\237\246\79\191\73\0A\255\5\53\0\129\4\z\160\196\18\0T\255\0\15\178\7\5\217\41\58\0A\255\0\0\130\0\0\71\217\116\0G\255\203\14\42\6\18\78\192\1\1C\255\246\137\253\16\240\216\213\117\0T\255\170\218\248\201\230\203\71\13\0C\255\17\90\116\19\37\z\55\86\58\0A\255\37\187\227\250\238\143\240\2\0A\255\153\156\84\233\192\123\254\13\0C\255\196\129\247\60\139\122\82\22\0T\255\187\15\2\7\11\232\169\106\0G\255\78\185\251\218\171\83\130\33\0G\255\247\161\255\75\207\z\174\142\28\0C\255\4\235\255\253\255\246\50\58\0G\255\212\23\80\6\31\136\13\75\0A\255\250\154\34\224\155\234\169\2\0C\255\253\131\113\214\236\45\121\16\0C\255\213\186\150\217\181\199\38\34\0C\255\246\107\238\80\176\z\159\2\0\0G\255\255\254\211\255\255\13\9\122\0T\255\201\150\79\241\199\178\252\23\0T\255\239\49\165\43\84\96\15\33\0A\255\5\147\101\95\88\214\204\111\0C\255\203\25\3\8\9\229\75\145\0C\255\14\109\3\195\54\z\162\14\3\0G\255\86\121\64\211\162\222\120\27\0C\255\0\0\152\0\1\168\12\197\0A\255\248\204\254\93\237\137\207\189\0G\255\1\51\1\11\3\248\56\11\0C\255\242\94\105\27\58\222\196\21\0G\255\236\105\252\1\80\z\144\4\7\0C\255\44\85\4\122\48\177\164\74\0G\255\225\42\2\24\30\216\167\110\0A\255\28\207\252\196\202\116\189\4\0T\255\24\223\246\237\151\118\228\30\0A\255\226\110\236\172\159\2\181\152\0A\255\244\65\29\52\115\z\197\206\177\0T\255\15\193\188\208\203\138\43\31\0T\255\255\196\255\243\250\35\69\110\0T\255\7\48\154\8\36\203\193\59\0T\255\217\23\1\10\18\156\80\67\0T\255\48\71\5\66\38\208\129\91\0A\255\133\12\6\2\10");
    const m: number, filter: buffer, s: buffer = sizeof(binary_buffer) // 11, calloc(131072), calloc(80);
    local found: number = 0;
    for i: number = 0, m - 1 do
        const low_bits_uint8: number = bit32.band(buffer.readu32(binary_buffer, i * 11), 0xFFFFF);
        buffer.writeu8(filter, bit32.rshift(low_bits_uint8, 3), bit32.bor(buffer.readu8(filter, bit32.rshift(low_bits_uint8, 3)), bit32.lshift(1, bit32.band(low_bits_uint8, 7))));
    end;
    for i: number = 0, sizeof(dna_buffer) - 10, 10 do
        const id: number = buffer.readu32(dna_buffer, i);
        const low_bits_uint8: number = bit32.band(id, 0xFFFFF);
        if (bit32.btest(buffer.readu8(filter, bit32.rshift(low_bits_uint8, 3)), bit32.lshift(1, bit32.band(low_bits_uint8, 7)))) then -- marker ;3
            const packed: number = buffer.readu16(dna_buffer, i + 8);
            for i: number = 0, m - 1 do
                if (buffer.readu32(binary_buffer, i * 11) == id and not bit32.btest(packed, 0x800) and bit32.extract(packed, 5, 3) ~= 0 and bit32.extract(packed, 8, 3) ~= 0) then
                    const a: number = 1 + bit32.band(bit32.rshift(buffer.readu8(binary_buffer, i * 11 + 4), 1), 3); -- A C T G
                    buffer.writeu8(binary_buffer, i * 11 + 5, ((bit32.extract(packed, 5, 3) == a and 1) or 0) + ((bit32.extract(packed, 8, 3) == a and 1) or 0));
                    found += 1;
                end;
            end;
        end;
    end;
    for i: number = 0, 4 do
        buffer.writef64(s, i * 8, 0.2);
    end;
    for _: number = 1, 200 do
        local copies: number = 0;
        memset(s, 40, 0, 40);
        for i: number = 0, m - 1 do
            const carried: number = buffer.readu8(binary_buffer, i * 11 + 5);
            for z: number = (carried <= 2 and 1) or 3, 2 do
                local sum: number = 0;
                for k: number = 0, 4 do
                    const f: number = (buffer.readu8(binary_buffer, i * 11 + 6 + k) + 1) / 257;
                    sum += buffer.readf64(s, k * 8) * ((z <= carried and f) or 1 - f);
                end;
                for k: number = 0, 4 do
                    const f: number = (buffer.readu8(binary_buffer, i * 11 + 6 + k) + 1) / 257;
                    buffer.writef64(s, 40 + k * 8, buffer.readf64(s, 40 + k * 8) + buffer.readf64(s, k * 8) * ((z <= carried and f) or 1 - f) / sum);
                end;
                copies += 1;
            end;
        end;
        for i: number = 0, 4 do
            buffer.writef64(s, i * 8, (copies > 0 and buffer.readf64(s, 40 + i * 8) / copies) or 0.2);
        end;
    end;
    const per_conception: number = (10 ^ -7.6 - 10 ^ -8.48) / (0.88 * math.log(10));
    const population_buffer: buffer = buffer.fromstring("\50\50\7African\180\120\15Native-American\46\24\10East-Asian\46\5\8European\46\24\11South-Asian");
    const steps: number = math.max(0, (year_int - 1300) * 10);
    const chance_buffer: buffer = calloc(steps * 8 + 8);
    for z: number = 1, steps do
        local res: number = 0;
        for i: number = 200, 350 do 
            res += ((z > i and buffer.readf64(chance_buffer, (z - i) * 8)) or 1) * (((i == 200 or i == 350) and 0.5) or 1);
        end;
        buffer.writef64(chance_buffer, z * 8, per_conception * res / 150);
    end;
    local chance: number, p: number = 0, 0;
    for i: number = 0, 4 do
        const t: number, span: number = (year_int - 1300 - buffer.readu8(population_buffer, p)) * 10, buffer.readu8(population_buffer, p + 1) * 10;
        local total: number = 0;
        for i: number = 0, span - 1 do
            total += (t > i and buffer.readf64(chance_buffer, (t - i) * 8)) or 1;
        end;
        chance += buffer.readf64(s, i * 8) * math.log10(total / span);
        p += 3 + buffer.readu8(population_buffer, p + 2);
    end;
    return chance;
end;
local main = function(): number
    const args: {[number]: string} = read_stdin();
    const dna_file_path: string = args[2];
    const year_str: string = args[3];
    if (not dna_file_path or strlen(dna_file_path) < 1) then
        printf("File expected");
        return -1;
    end;
    if (not string.find(dna_file_path, ".txt")) then
        printf("Text file expected");
        return -1;
    end;
    const year_asint: number = tonumber(year_str) :: number;
    if (not year_str or not year_asint) then
        printf("Birthyear expected");
        return -1;
    end;
    local handle = fs.open(dna_file_path, "r");
    if (not handle) then
        printf("Failed to open DNA file");
        return -1;
    end;
    local contents = fs.read(handle);
    local dna_buffer = buffer.fromstring(contents);
    if (not dna_buffer or sizeof(dna_buffer) < 1) then
        printf("Not enough memory or file empty.");
        fs.close(handle);
        return -1;
    end;
    contents = nil :: never; -- free a bit of memory, these files are huge.
    print("Year", year_asint);
    print("DNA", dna_buffer);
    const record_buffer: buffer = parse_dna(dna_buffer);
    const chance: number = simulation(record_buffer, year_asint);
    print("Chance of you being born without the black death", (chance > -3 and math.round(1000 * 10 ^ chance) / 10 .. "%") or "0." .. string.rep("0", -math.floor(chance) - 3) .. math.round(10 ^ (chance % 1 + 1)) .. "%");
    print("Would I be born if the black death never occurred?");
    print(chance > math.log10(0.5) and "Yes" or "Probably not");
    fs.close(handle);
    return 0;
end;
print("Program exit with code", main());
