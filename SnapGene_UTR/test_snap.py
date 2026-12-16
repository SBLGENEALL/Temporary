"""Optional integration test. Supply Biopython Tests/SnapGene/sample-f.dna."""
from pathlib import Path
import csv, sys, tempfile, io
from Bio import SeqIO
from combine import read_utr, pack, unpack, run, transform, locate

def test(path):
    data=path.read_bytes()
    blocks,s=unpack(data)
    original=SeqIO.read(io.BytesIO(data),'snapgene')
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)
        for sub in ('Plasmid','UTR'):
            (root/sub).mkdir()
        for i in range(9,0,-1):
            (root/'Plasmid'/f'{i}. P v{i}.dna').write_bytes(data)
        for i in range(5,0,-1):
            (root/'UTR'/f'{i}.U{i}.fa').write_text('>test\n'+'ACGT'*i)
        for case,p in enumerate((60,995,60,995)):
            if case==2:
                for fa in (root/'UTR').glob('*.fa'):
                    bases=fa.read_bytes().splitlines()[1]
                    fa.with_suffix('.dna').write_bytes(pack([blocks[0],(0,b'\x02'+bases)]))
                    fa.unlink()
            marker=(s+s)[p:p+16]
            (root/'UTR_placeholder.txt').write_text(marker)
            out=run(root)
            files=list((out/'individual').glob('*.dna'))
            expected_ids=[f'{5*(i-1)+j}. P v{i}_U{j}' for i in range(1,10) for j in range(1,6)]
            assert sorted(f.stem for f in files)==sorted(expected_ids)
            with (out/'summary.csv').open(encoding='utf-8-sig') as f:
                assert [row['ID'] for row in csv.DictReader(f)]==expected_ids
            assert [r.id for r in SeqIO.parse(out/'all_45.fasta','fasta')]==[k.replace(' ','_') for k in expected_ids]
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
        try:
            read_utr(root/'Plasmid'/'1. P v1.dna')
        except ValueError as exc:
            assert '원형 UTR' in str(exc)
        else:
            raise AssertionError('Circular UTR accepted')
    print('180 files passed', [x.type for x in original.features])

if __name__=='__main__':
    test(Path(sys.argv[1]))
