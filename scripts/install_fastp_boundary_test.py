#!/usr/bin/env python3
from pathlib import Path
s = Path('src/utils/streams.rs').read_text()
start = s.index('    fn create_test_run_config()')
brace = s.index('{', start)
depth = 1
end = brace + 1
while depth:
    depth += (s[end] == '{') - (s[end] == '}')
    end += 1
helper = s[start:end]
p = Path('src/pipelines/short_read_mngs.rs')
t = p.read_text()
if 'mod fastp_saved_input_audit' in t:
    raise SystemExit('Already installed; no changes made')
body = Path(__file__).with_name('fastp_boundary_module.rs').read_text()
with p.with_name('short_read_mngs.rs.before_fastp_audit').open('xb') as f:
    f.write(p.read_bytes())
p.write_text(t + '\n' + body.replace('// CONFIG_HELPER', helper))
print('Installed ignored test; production functions unchanged.')
