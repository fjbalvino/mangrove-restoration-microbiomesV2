"""Package derived tables only, excluding private matrices."""
from pathlib import Path
import sys
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
target=Path(sys.argv[1])
paths=sorted(target.glob('*.tsv'))
assert len(paths)==9
paths.append(Path(__file__).with_name('DATA.txt'))
with ZipFile(target/'Supplementary_Data_2.zip','x',compression=ZIP_DEFLATED) as z:
    for p in paths:
        z.write(p,p.name)
    z.writestr('checksums.sha256',''.join(sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in paths))
