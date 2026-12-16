"""Optional integration test. Supply Biopython Tests/SnapGene/sample-f.dna."""
from pathlib import Path
import sys, tempfile, io
from Bio import SeqIO
from combine import pack, unpack, run, transform, locate

def test(path):
    data=path.read_bytes()
    blocks,s=unpack(data)
    original=SeqIO.read(io.BytesIO(data),'snapgene')
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        for sub in ('Plasmid','UTR'):
            (root/sub).mkdir()
        for i in range(9):
            (root/'Plasmid'/f'P{i}.dna').write_bytes(data)
        for i in range(1,6):
            (root/'UTR'/f'U{i}.fa').write_text('>test\n'+'ACGT'*i)
        for p in (60,995):
            marker=(s+s)[p:p+16]
            (root/'UTR_placeholder.txt').write_text(marker)
            out=run(root)
            files=list((out/'individual').glob('*.dna'))
            assert len(files)==45
            for file in files:
                u='ACGT'*int(file.stem[-1])
                expected=s[:p]+u+s[p+16:] if p==60 else u+s[11:p]
                record=SeqIO.read(file,'snapgene')
                assert str(record.seq)==expected
                assert record.annotations['topology']=='circular'
                assert len(record.features)==len(original.features)>0
                for a,b in zip(original.features,record.features):
                    assert a.qualifiers==b.qualifiers
                    assert a.extract(original.seq)==b.extract(record.seq)
    print('90 files passed', [x.type for x in original.features])

if __name__=='__main__':
    test(Path(sys.argv[1]))
