function recovery_worker(mailbox, ready)
assert(license('test', 'MATLAB') == 1, 'MATLAB license unavailable');
write_json(ready, struct('ready', true, 'version', version));
request_path = fullfile(mailbox, 'request.json');
response_path = fullfile(mailbox, 'response.json');
while ~isfile(fullfile(mailbox, 'STOP'))
    if ~isfile(request_path)
        pause(0.2);
        continue;
    end
    request = jsondecode(fileread(request_path));
    delete(request_path);
    diary(request.log);
    response = struct('key', request.key, 'ok', false, 'error', '');
    try
        assert(license('test', 'MATLAB') == 1, 'MATLAB license unavailable');
        clear functions;
        eval(request.expression);
        response.ok = true;
    catch failure
        response.error = getReport(failure, 'extended', 'hyperlinks', 'off');
        fprintf(2, '%s\n', response.error);
    end
    diary off;
    write_json(response_path, response);
end
end

function write_json(destination, value)
temporary = [destination '.tmp'];
output = fopen(temporary, 'w');
assert(output >= 0, 'Cannot create worker receipt');
fprintf(output, '%s\n', jsonencode(value));
fclose(output);
movefile(temporary, destination, 'f');
end
