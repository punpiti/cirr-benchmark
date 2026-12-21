% IO adapter only; official alignreadsvq and C kernel remain unchanged.
args = argv(); source = args{1}; work = args{2};
addpath(source);
function records = read_records(path)
  h = fopen(path, 'r'); records = struct('Header', {}, 'Sequence', {});
  n = 0;
  while true
    line = fgetl(h); if ~ischar(line), break; end
    if isempty(line), continue; end
    if line(1) == '>'
      n = n + 1; records(n).Header = line(2:end); records(n).Sequence = '';
    else
      records(n).Sequence = [records(n).Sequence upper(strtrim(line))];
    end
  end
  fclose(h);
end
reference = read_records(fullfile(work, 'reference.fa'));
reads = read_records(fullfile(work, 'reads.fa'));
for i=1:numel(reads), reads(i).Quality = repmat('I',1,length(reads(i).Sequence)); end
options = struct('reference',reference(1),'setsize',0,'mapping',[], ...
 'weight',0,'indel_cost',1.3,'indel_weight',0.09,'trimend',0.05, ...
 'rindex',dlmread(fullfile(work,'read_order.txt')));
[result, positions, distances] = alignreadsvq(reads, [], '', options);
h = fopen(fullfile(work,'nucleoveq.fasta'),'w');
fprintf(h, '>Nucleoveq\n%s\n',result(1).Sequence); fclose(h);
save('-mat7-binary', fullfile(work,'alignment.mat'), 'positions', 'distances');
