function nucleoveq_contigs_batch(manifest_path)
% Run a bounded list of independent Nucleoveq jobs in one licensed session.
% Every job writes its own atomic receipt before the next job starts.
assert(license('test', 'MATLAB') == 1, 'MATLAB license unavailable');
manifest = jsondecode(fileread(manifest_path));
for i = 1:numel(manifest.jobs)
    job = manifest.jobs(i);
    receipt_path = fullfile(job.work, 'matlab-receipt.json');
    if isfile(receipt_path)
        continue;
    end
    diary(fullfile(job.work, 'nucleoveq.log'));
    receipt = struct('key', job.key, 'ok', false, 'error', '', ...
        'started_unix', posixtime(datetime('now')));
    try
        assert(license('test', 'MATLAB') == 1, 'MATLAB license unavailable');
        clear functions;
        addpath(manifest.code, '-begin');
        nucleoveq_contigs_job(manifest.source, manifest.kernel, job.work);
        receipt.ok = true;
    catch failure
        receipt.error = getReport(failure, 'extended', 'hyperlinks', 'off');
        fprintf(2, '%s\n', receipt.error);
    end
    receipt.finished_unix = posixtime(datetime('now'));
    diary off;
    write_json(receipt_path, receipt);
end
end

function write_json(destination, value)
temporary = [destination '.tmp'];
output = fopen(temporary, 'w');
assert(output >= 0, 'Cannot create batch receipt');
fprintf(output, '%s\n', jsonencode(value));
fclose(output);
movefile(temporary, destination, 'f');
end
