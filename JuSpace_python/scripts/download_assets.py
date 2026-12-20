"""Install pinned assets, converting upstream null maps to NPZ at installation."""
import hashlib
import json
from pathlib import Path
import urllib.request
from juspace.analysis import PROJECT_ROOT
from juspace.null_storage import convert_mat, read_null_npz


def git_sha(path):
    content = path.read_bytes()
    return hashlib.sha1(f'blob {len(content)}\0'.encode()+content).hexdigest()


def main():
    manifest = json.loads((PROJECT_ROOT/'assets-manifest.json').read_text())
    data = PROJECT_ROOT/'data'
    staging = PROJECT_ROOT/'.tools/asset-downloads'
    for asset in manifest:
        original = data/asset['path']
        is_null = asset['path'].startswith('nullMaps/') and original.suffix == '.mat'
        target = original.with_suffix('.npz') if is_null else original
        if target.exists():
            try:
                if is_null:
                    read_null_npz(target, asset['sha'])
                    continue
                if git_sha(target) == asset['sha']:
                    continue
            except (ValueError, KeyError, OSError):
                pass
        if is_null and original.exists() and git_sha(original) == asset['sha']:
            convert_mat(original, target, asset['sha'], remove_source=True)
            continue
        staging.mkdir(parents=True, exist_ok=True)
        temporary = staging/(asset['sha']+original.suffix)
        print('Downloading', asset['path'], flush=True)
        urllib.request.urlretrieve(asset['url'], temporary)
        if git_sha(temporary) != asset['sha']:
            raise ValueError(f'Upstream checksum mismatch: {asset["path"]}')
        if is_null:
            convert_mat(temporary, target, asset['sha'], remove_source=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            temporary.replace(target)
    print('All assets verified; null maps are stored as NPZ.')


if __name__ == '__main__':
    main()
