"""Self-contained taxonomy required by blastdbcheck's metadata check."""
import os
from pathlib import Path
import struct
import tempfile
from unittest.mock import patch


def install_taxonomy_fixture(testcase):
    directory = tempfile.TemporaryDirectory()
    testcase.addCleanup(directory.cleanup)
    taxonomy = Path(directory.name)
    (taxonomy / 'taxdb.bti').write_bytes(struct.pack('>8I', 0x8739, 1, 0, 0, 0, 0, 9606, 0))
    (taxonomy / 'taxdb.btd').write_bytes(b'Homo sapiens\thuman\tprimates\tEukaryota')
    environment = patch.dict(os.environ, {'BLASTDB': str(taxonomy), 'NCBI': str(taxonomy),
                                         'NCBI_DONT_USE_NCBIRC': '1'})
    environment.start()
    testcase.addCleanup(environment.stop)
