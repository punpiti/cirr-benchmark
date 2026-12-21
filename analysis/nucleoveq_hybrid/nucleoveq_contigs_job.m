function nucleoveq_contigs_job(source, kernel, work)
% Feed every Trinity contig to the unchanged Nucleoveq learner.
addpath(source);
addpath(kernel, '-begin');
reference = read_records(fullfile(work, 'reference.fa'));
contigs = read_records(fullfile(work, 'Trinity.fasta'));
assert(~isempty(contigs), 'Trinity returned no contigs');
for i = 1:numel(contigs)
    contigs(i).Quality = repmat('I', 1, length(contigs(i).Sequence));
end
options = struct('reference', reference(1), 'setsize', 0, 'mapping', [], ...
    'weight', 0, 'indel_cost', 1.3, 'indel_weight', 0.09, 'trimend', 0.05, ...
    'rindex', dlmread(fullfile(work, 'contig_order.txt')));
[result, positions, distances] = alignreadsvq(contigs, [], '', options);
output = fopen(fullfile(work, 'nucleoveq.fasta'), 'w');
assert(output >= 0, 'Cannot create Nucleoveq output');
fprintf(output, '>Nucleoveq_Trinity\n%s\n', result(1).Sequence);
fclose(output);
save(fullfile(work, 'alignment.mat'), 'positions', 'distances', '-v7');
end

function records = read_records(path)
input = fopen(path, 'r');
assert(input >= 0, 'Cannot open FASTA input');
records = struct('Header', {}, 'Sequence', {});
n = 0;
while true
    line = fgetl(input);
    if ~ischar(line), break; end
    if isempty(line), continue; end
    if line(1) == '>'
        n = n + 1;
        records(n).Header = line(2:end);
        records(n).Sequence = '';
    else
        records(n).Sequence = [records(n).Sequence upper(strtrim(line))];
    end
end
fclose(input);
end
