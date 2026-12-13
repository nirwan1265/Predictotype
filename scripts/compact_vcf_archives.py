#!/usr/bin/env python3
"""Losslessly archive VCF text; delete sources only after full SHA256 verification.

Archives use zstd, not BGZF: restore to VCF/BGZF before standard genomic tools.
The compressed gzip container changes, but the decompressed VCF is byte-identical.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

BLOCK = 8 * 1024 * 1024

def checksum_stream(stream):
    digest = hashlib.sha256()
    size = 0
    while True:
        block = stream.read(BLOCK)
        if not block:
            break
        digest.update(block)
        size += len(block)
    return digest.hexdigest(), size

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('--pattern', default='hmp321_282_agpv4_chr*.vcf.gz')
    p.add_argument('--remove-originals', action='store_true')
    p.add_argument('--level', type=int, default=12)
    p.add_argument('--threads', type=int, default=8)
    args = p.parse_args()
    zstd = shutil.which('zstd')
    if not zstd:
        p.error('Install zstd first')
    directory = args.directory.resolve()
    sources = sorted(directory.glob(args.pattern), key=lambda x: x.stat().st_size)
    manifest = directory / 'lossless_archive_manifest.jsonl'
    for source in sources:
        if not (source.name.endswith('.vcf.gz') or source.name.endswith('.vcf')):
            raise ValueError(f'Not a VCF: {source}')
        target = source.with_suffix('') if source.suffix == '.gz' else source
        target = Path(str(target) + '.zst')
        temporary = Path(str(target) + '.partial')
        if target.exists() or temporary.exists():
            raise FileExistsError(f'Inspect existing archive before resuming: {target}')
        original = source.stat()
        if shutil.disk_usage(directory).free < original.st_size + 2 * 1024**3:
            raise RuntimeError('Insufficient working space; originals have been retained')
        started = time.time()
        print(f'Compressing {source.name} ({original.st_size / 1024**3:.2f} GiB)', flush=True)
        digest = hashlib.sha256()
        text_bytes = 0
        opener = gzip.open if source.suffix == '.gz' else open
        with open(temporary, 'xb') as output:
            process = subprocess.Popen([zstd, f'-{args.level}', f'-T{args.threads}', '-c'], stdin=subprocess.PIPE, stdout=output)
            try:
                with opener(source, 'rb') as input_file:
                    while True:
                        block = input_file.read(BLOCK)
                        if not block:
                            break
                        digest.update(block)
                        text_bytes += len(block)
                        process.stdin.write(block)
                process.stdin.close()
                if process.wait() != 0:
                    raise RuntimeError('zstd compression failed')
                output.flush()
                os.fsync(output.fileno())
            except BaseException:
                process.kill()
                process.wait()
                raise
        print(f'Verifying complete VCF text: {source.name}', flush=True)
        process = subprocess.Popen([zstd, '-dc', str(temporary)], stdout=subprocess.PIPE)
        actual, actual_size = checksum_stream(process.stdout)
        process.stdout.close()
        if process.wait() != 0 or actual != digest.hexdigest() or actual_size != text_bytes:
            raise RuntimeError('Archive verification failed; original retained')
        current = source.stat()
        if (current.st_size, current.st_mtime_ns, current.st_ino) != (original.st_size, original.st_mtime_ns, original.st_ino):
            raise RuntimeError('Source changed during compression; original retained')
        archive_bytes = temporary.stat().st_size
        if archive_bytes >= original.st_size:
            temporary.unlink()
            print('Archive was not smaller; original retained.', flush=True)
            continue
        os.rename(temporary, target)
        record = dict(source=source.name, archive=target.name, original_bytes=original.st_size,
                      archive_bytes=archive_bytes, vcf_text_bytes=text_bytes,
                      vcf_text_sha256=actual, verified=True, removal_requested=args.remove_originals,
                      seconds=round(time.time()-started, 1))
        with open(manifest, 'a') as log:
            log.write(json.dumps(record) + '\n')
            log.flush()
            os.fsync(log.fileno())
        if args.remove_originals:
            source.unlink()
        print(f'Verified {target.name}; saved {(original.st_size-archive_bytes)/1024**3:.2f} GiB; source removed={args.remove_originals}', flush=True)
    print('Finished. Verification manifest: ' + str(manifest), flush=True)

if __name__ == '__main__':
    main()
