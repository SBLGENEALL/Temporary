from pathlib import Path
import re, csv, datetime, tempfile
from itertools import product
ROOT = Path(__file__).resolve().parent
EXT = {'.fa','.fas','.fasta','.fna'}

def read(path, raw=False):
    data=path.read_bytes()
    if data[5:13]==b'SnapGene':
        raise ValueError(f'{path.name} — SnapGene 바이너리입니다. UTR 파일은 .dna 확장자 그대로 사용하고 placeholder는 텍스트로 입력하세요.')
    if data.startswith((b'PK\x03\x04',b'\xd0\xcf\x11\xe0',b'\x1f\x8b')):
        raise ValueError(f'{path.name} — 압축 파일 또는 문서입니다. 일반 텍스트로 저장하세요.')
    if data.startswith((b'\xff\xfe',b'\xfe\xff')):
        try:
            data=data.decode('utf-16').encode('utf-8')
        except UnicodeError as exc:
            raise ValueError(f'{path.name} — UTF-16 파일이 손상되었습니다. UTF-8로 다시 저장하세요.') from exc
    if b'\x00' in data:
        raise ValueError(f'{path.name} — 바이너리 또는 인코딩을 확인할 수 없는 파일입니다. UTF-8 텍스트로 저장하세요.')
    if data.startswith(b'\xef\xbb\xbf'):
        data=data[3:]
    # IDs come from filenames. Never decode unused header bytes as sequence.
    data=data.strip()
    if data.startswith(b'>'):
        parts=data.splitlines(keepends=True)
        data=b'>ID\n'+b''.join(parts[1:])
    for codec in ('utf-8','cp949','cp1252'):
        try:
            lines=data.decode(codec).strip().splitlines()
            break
        except UnicodeDecodeError:
            continue
    else:
        raise ValueError(f'{path.name} — 인코딩 오류입니다. UTF-8 텍스트로 다시 저장하세요.')
    if lines and lines[0].startswith('>'):
        lines=lines[1:]
    elif not raw:
        raise ValueError(f'{path.name} — FASTA 헤더(>)가 없습니다.')
    s=''.join(''.join(lines).split())
    if not s.isascii():
        raise ValueError(f'{path.name} — 서열 본문에 DNA 이외의 문자가 있습니다. 원본을 확인하세요.')
    if not re.fullmatch('[ACGTRYSWKMBDHVN]+', s.upper(), re.ASCII) or not s.isascii():
        raise ValueError(f'{path.name} — DNA 서열 하나를 입력하세요. 빈 서열, 복수 레코드, 잘못된 문자 등을 확인하세요.')
    return s

def numbered_files(root,folder,extensions,count):
    paths=sorted(p for p in (root/folder).iterdir()
                 if p.is_file() and p.suffix.lower() in extensions)
    if len(paths)!=count:
        raise ValueError(f'{folder} 폴더에 파일 {count}개가 필요합니다. 현재 {len(paths)}개')
    numbered={}
    for path in paths:
        match=re.fullmatch(r'\s*([0-9]+)\.\s*(.*)',path.stem)
        if not match:
            continue
        index=int(match[1])
        name=match[2].strip()
        if not name or not 1<=index<=count or index in numbered:
            raise ValueError(f'{folder}: {path.name} — 이름과 번호를 확인하세요. 1~{count}번을 한 번씩 사용하세요.')
        numbered[index]=(path,name)
    if not numbered:
        return [(i,p,p.stem) for i,p in enumerate(paths,1)]
    if len(numbered)!=count:
        missing=sorted(set(range(1,count+1))-numbered.keys())
        raise ValueError(f'{folder}: 번호 누락 {missing}. "1. 이름" 형식을 사용하세요.')
    return [(i,*numbered[i]) for i in sorted(numbered)]

def locate(seq,marker):
    s,m=seq.upper(),marker.upper()
    if len(m)>=len(s):
        raise ValueError('placeholder 길이가 플라스미드 길이 이상입니다.')
    circle=s+s[:len(m)-1]
    rc=m.translate(str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN'))[::-1]
    pos=circle.find(m)
    rev=rc!=m and rc in circle
    if pos<0:
        raise ValueError('역상보 방향에만 일치합니다. 서열 방향을 확인하세요.' if rev else 'placeholder 일치 위치가 없습니다.')
    if circle.find(m,pos+1)>=0 or rev:
        raise ValueError('여러 위치에 일치합니다(역상보 포함).')
    return pos

def replace(seq,pos,size,utr):
    end=pos+size
    if end<=len(seq):
        return seq[:pos]+utr+seq[end:]
    return utr+seq[end-len(seq):pos]

def cell(s):
    return "'"+s if isinstance(s,str) and s.startswith(('=','+','-','@')) else s

import struct
import uuid
import xml.etree.ElementTree as ET

def unpack(data, *, circular=True):
    blocks=[]
    i=0
    while i<len(data):
        if len(data)-i<5:
            raise ValueError('잘린 패킷 헤더')
        tag,n=struct.unpack_from('>BI',data,i)
        i+=5
        if i+n>len(data):
            raise ValueError('잘린 패킷')
        blocks.append((tag,data[i:i+n]))
        i+=n
    if not blocks or blocks[0][0]!=9 or not blocks[0][1].startswith(b'SnapGene'):
        raise ValueError('SnapGene 파일 형식을 확인하세요.')
    dna=[b for t,b in blocks if t==0]
    if len(dna)!=1 or len(dna[0])<2:
        raise ValueError('DNA 서열 레코드 하나가 필요합니다.')
    if not circular and dna[0][0]&1:
        raise ValueError('원형 UTR 파일입니다. UTR 구간만 담은 선형 .dna 또는 FASTA를 사용하세요.')
    if circular and not dna[0][0]&1:
        raise ValueError('지원되는 원형 DNA 레코드가 하나 필요합니다.')
    return blocks,dna[0][1:].decode('ascii')

def read_utr(path):
    if path.suffix.lower()!='.dna':
        return read(path)
    try:
        _,seq=unpack(path.read_bytes(),circular=False)
        if not re.fullmatch('[ACGTRYSWKMBDHVN]+',seq,re.I|re.ASCII):
            raise ValueError('UTR DNA 서열에 지원하지 않는 문자가 있습니다.')
        return seq
    except ValueError as exc:
        raise ValueError(f'{path.name} — {exc}') from exc

def pack(blocks):
    return b''.join(struct.pack('>BI',t,len(b))+b for t,b in blocks)

def transform(blocks,s,p,m,u,label):
    new=replace(s,p,m,u)
    n,N=len(s),len(new)
    origin=p if p+m<=n else 0
    report=[]
    result=[]

    def move(r,base):
        if not re.fullmatch(r'\d+-\d+',r):
            raise ValueError('지원하지 않는 좌표 '+r)
        a,b=[int(x)-base for x in r.split('-')]
        if not (0<=a<n and 0<=b<n):
            raise ValueError('범위 밖 좌표 '+r)
        # Rotate both endpoints to the start of the edit.
        x,y=(a-p)%n,(b-p)%n
        if (b-a)%n==n-1 and x<m and x!=0:
            if a==0: return f"{base}-{N-1+base}","contains"
            return None,"partial"
        if x>=m and y>=x:
            kind='outside'
        elif (x==0 or x>=m) and y>=m-1 and (x==0 or y<x):
            kind='exact' if (x,y)==(0,m-1) else 'contains'
        else:
            return None,'partial'
        start=(origin+(0 if x==0 else x+N-n))%N
        stop=(origin+y+N-n)%N
        return f'{start+base}-{stop+base}',kind

    for t,d in blocks:
        if t in (2,3,7,11):
            if t in (7,11) and 'history omitted' not in report:
                report.append('history omitted')
            continue
        # Alignments refer to the original template, not the edited molecule.
        if t in (16,18):
            report.append('original alignments/traces omitted')
            continue
        if t in (1,19,20,21):
            raise ValueError(f'지원하지 않는 부가 데이터 패킷 {t}. 원본을 유지합니다.')
        if t==0:
            d=d[:1]+new.encode('ascii')
        elif t in (5,6,10,17):
            xml=ET.fromstring(d)
            if t==17:
                if xml.tag!='AlignableSequences':
                    raise ValueError('인식할 수 없는 정렬 메타데이터 (패킷 17)')
                if len(xml):
                    report.append('original alignments/traces omitted')
                    # Keep the empty settings container without dangling IDs.
                    xml[:]=[]
            if t==6:
                for node in xml.findall('UUID'):
                    node.text=str(uuid.uuid4())
                for node in xml.findall('ConfirmedExperimentally'):
                    node.text='0'
                for node in xml.findall('LastModified'):
                    now=datetime.datetime.now(datetime.timezone.utc)
                    node.text=f'{now.year}.{now.month}.{now.day}'
                    node.set('UTC',now.strftime('%H:%M:%S'))
            if t==10:
                for f in xml.iter('Feature'):
                    name=f.get('name','?')
                    segs=list(f.iter('Segment'))
                    for seg in segs:
                        value,kind=move(seg.get('range',''),1)
                        if kind=='partial':
                            raise ValueError(f'부분 중첩 feature: {name} {seg.get("range")}')
                        if kind=='exact' and len(segs)==1 and name.lower()=='utr_placeholder':
                            f.set('name',label)
                        elif kind!='outside':
                            report.append('review feature '+name)
                        seg.set('range',value)
            if t==5:
                for primer in xml.iter('Primer'):
                    for site in list(primer.findall('BindingSite')):
                        value,kind=move(site.get('location',''),0)
                        if kind!='outside':
                            primer.remove(site)
                            report.append('review primer '+primer.get('name','?'))
                            continue
                        site.set('location',value)
                        for c in site.iter('Component'):
                            if 'hybridizedRange' in c.attrib:
                                value,kind=move(c.get('hybridizedRange'),0)
                                if kind!='outside':
                                    raise ValueError('primer component가 교체 영역과 겹칩니다.')
                                c.set('hybridizedRange',value)
            d=ET.tostring(xml,encoding='utf-8')
        elif t not in (8,9,13,14,28):
            report.append(f'unverified packet {t}')
        result.append((t,d))
    return pack(result),new,' | '.join(dict.fromkeys(report))

def run(root=ROOT):
    for folder in ('Plasmid','UTR'):
        (root/folder).mkdir(exist_ok=True)
    marker=root/'UTR_placeholder.txt'
    marker.touch(exist_ok=True)
    if not marker.stat().st_size:
        raise ValueError('Plasmid에 .dna 9개, UTR에 선형 .dna 또는 FASTA 5개를 넣고 UTR_placeholder.txt에 기존 DNA 서열을 저장한 후 다시 실행하세요.')
    m=read(marker,True)
    paths=numbered_files(root,'Plasmid',{'.dna'},9)
    utrs=[(i,path.name,label,read_utr(path)) for i,path,label in numbered_files(root,'UTR',EXT|{'.dna'},5)]
    errors=[]
    with tempfile.TemporaryDirectory(dir=root) as temp:
        work=Path(temp)/'output'
        (work/'individual').mkdir(parents=True)
        with (work/'all_45.fasta').open('w',encoding='utf-8') as multi, (work/'summary.csv').open('w',encoding='utf-8-sig',newline='') as f:
            table=csv.writer(f)
            table.writerow(['ID','Plasmid','UTR','Original_bp','Placeholder_bp','Original_start_1based','New_start_1based','UTR_bp','Final_bp','Review'])
            for pi,path,promoter in paths:
                try:
                    blocks,s=unpack(path.read_bytes())
                    pos=locate(s,m)
                    for ui,name,label,u in utrs:
                        number=(pi-1)*len(utrs)+ui
                        key=f'{number}. {promoter}_{label}'
                        fasta_id=re.sub(r'\s+','_',key)
                        data,new,notes=transform(blocks,s,pos,len(m),u,label)
                        file=work/'individual'/(key+'.dna')
                        file.write_bytes(data)
                        check,seq=unpack(file.read_bytes())
                        if seq!=new or len(seq)!=len(s)-len(m)+len(u):
                            raise ValueError('저장 후 검증 실패')
                        for t,d in check:
                            if t in (5,6,10): ET.fromstring(d)
                        multi.write('>'+fasta_id+'\n'+new+'\n')
                        start=pos+1 if pos+len(m)<=len(s) else 1
                        table.writerow(map(cell,[key,path.name,name,len(s),len(m),pos+1,start,len(u),len(seq),notes]))
                except (ValueError,ET.ParseError) as exc:
                    errors.append(path.name+' — '+str(exc))
        if errors:
            raise ValueError('\n'+'\n'.join(errors))
        dest=root/datetime.datetime.now().strftime('Results_%Y%m%d_%H%M%S_%f')
        work.rename(dest)
    return dest

if __name__=='__main__':
    try:
        print('45개 생성 완료. summary.csv의 Review 열을 확인하세요.',run())
    except (ValueError,OSError) as exc:
        print('생성 중단',exc)
        raise SystemExit(1)
