from pathlib import Path
import argparse, tarfile, shutil

parser=argparse.ArgumentParser();parser.add_argument('--verify-only',action='store_true')
parser.add_argument('--project-root',type=Path,default=Path(__file__).resolve().parents[1]);args=parser.parse_args()
root=args.project_root.resolve()
for accession in ['GSE138709','GSE142784']:
    source=root/'data/raw'/accession/(accession+'_RAW.tar')
    destination=(root/'data/raw'/accession/'counts').resolve()
    if not args.verify_only:destination.mkdir(parents=True,exist_ok=True)
    with tarfile.open(source) as archive:
        members=[m for m in archive.getmembers() if m.isfile() and m.name.endswith('.csv.gz')]
        assert len(members)==(8 if accession=='GSE138709' else 2)
        for member in members:
            final=(destination/Path(member.name).name).resolve()
            assert final.is_relative_to(destination)
            if args.verify_only:continue
            if final.exists():
                assert final.stat().st_size==member.size
                continue
            with archive.extractfile(member) as reader,final.open('wb') as writer:shutil.copyfileobj(reader,writer)
    print(accession,len(members),'verified' if args.verify_only else 'available')
