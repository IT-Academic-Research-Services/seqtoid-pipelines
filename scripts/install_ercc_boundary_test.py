#!/usr/bin/env python3
"""Run from repository root. Adds one ignored audit test; backs up streams.rs."""
from pathlib import Path
import hashlib

source = Path('src/utils/streams.rs')
snippet = Path(__file__).with_name('ercc_saved_bam_boundary.rs').read_text()
text = source.read_text()
marker = '    // Regression tests for read_child_output_to_vec.'
if 'async fn audit_saved_ercc_bam_boundary' in text:
    raise SystemExit('Audit test already installed; no changes made.')
if text.count(marker) != 1 or 'fn create_test_run_config()' not in text:
    raise SystemExit('Expected test-module anchors not found; no changes made.')
backup = source.with_name('streams.rs.before_ercc_boundary_audit')
with backup.open('xb') as fh:
    fh.write(source.read_bytes())
source.write_text(text.replace(marker, snippet + marker, 1))
print('Installed ignored test in', source)
print('Backup:', backup)
print('Original SHA256:', hashlib.sha256(backup.read_bytes()).hexdigest())
