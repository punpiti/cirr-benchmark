function nucleoveq_matlab_job(source, kernel, work)
% Input/output adapter for the unchanged upstream single-reference learner.
addpath(source);
addpath(kernel, '-begin');
reference = read_records(fullfile(work, 'reference.fa'));
reads = read_records(fullfile(work, 'reads.fa'));
for i=1:numel(reads)
    reads(i).Quality = repmat('I', 1, length(reads(i).Sequence));
end
options = struct('reference',reference(1),'setsize',0,'mapping',[], ...
    'weight',0,'indel_cost',1.3,'indel_weight',0.09,'trimend',0.05, ...
    'rindex',dlmread(fullfile(work,'read_order.txt')));
[result, positions, distances] = alignreadsvq(reads, [], '', options);
output = fopen(fullfile(work,'nucleoveq.fasta'),'w');
assert(output >= 0, 'Cannot create Nucleoveq output');
fprintf(output, '>Nucleoveq\n%s\n', result(1).Sequence);
fclose(output);
save(fullfile(work,'alignment.mat'), 'positions', 'distances', '-v7');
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
