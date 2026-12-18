from pathlib import Path

import molcat

import pytest
from rdkit import Chem


@pytest.fixture()
def args():
    return molcat.parse_args([])


def test_mols_from_file():
    lines = ['hello OCCO world c1ccccc1', 'N the end']

    mols = list(molcat.mols_from_file(lines))

    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['OCCO', 'c1ccccc1', 'N']


def test_mols_from_file_strict():
    with pytest.raises(ValueError, match='Invalid SMILES'):
        list(molcat.mols_from_file(['O', 'x'], strict=True))


def test_get_mols_from_smiles(args):
    args.file_or_smiles = 'O'
    mols = list(molcat.get_mols(args))
    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['O']


def test_get_mols_from_file_default(args):
    # By default, we should only get the first structure in the file.
    args.file_or_smiles = 'tests/test.sdf'
    mols = list(molcat.get_mols(args))
    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['C']


def test_get_mols_from_file_specific_structure(args):
    # We'll ask for structure 2. The file has the first 5 linear alkanes.
    args.file_or_smiles = 'tests/test.sdf'
    args.n = '2'
    mols = list(molcat.get_mols(args))
    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['CC']


def test_get_mols_from_file_range(args):
    # We'll ask for structures 2-3. The file has the first 5 linear alkanes.
    args.file_or_smiles = 'tests/test.sdf'
    args.n = '2-3'
    mols = list(molcat.get_mols(args))
    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['CC', 'CCC']


def test_get_mols_from_file_all(args):
    # We'll ask for structures 2-3. The file has the first 5 linear alkanes.
    args.file_or_smiles = 'tests/test.sdf'
    args.all = True
    mols = list(molcat.get_mols(args))
    got_smiles = [Chem.MolToSmiles(mol) for mol in mols]
    assert got_smiles == ['C', 'CC', 'CCC', 'CCCC', 'CCCCC']


def test_get_window_size_no_tty(monkeypatch, tmp_path):
    with open(tmp_path / 'out.txt', 'w') as fh:
        monkeypatch.setattr(molcat.sys, 'stdout', fh)
        assert molcat.get_window_size() == (0, 0)


def test_get_thumbnail_size():
    # 5 structures in 3 columns make 2 rows.
    assert molcat.get_thumbnail_size(3, 5, 900, 600) == (300, 300)
    # Without y, use the default aspect ratio.
    assert molcat.get_thumbnail_size(3, 5, 900) == (300, 180)


def test_numbered_paths():
    assert molcat.numbered_paths('a/x.png', 1) == [Path('a/x.png')]
    expected = [Path('a/x-1.png'), Path('a/x-2.png')]
    assert molcat.numbered_paths('a/x.png', 2) == expected


def run_main(monkeypatch, capsysbinary, argv):
    monkeypatch.setattr(molcat.sys, 'argv', ['molcat'] + argv)
    molcat.main()
    return capsysbinary.readouterr().out


def test_main_write_silent_by_default(monkeypatch, capsysbinary, tmp_path):
    # stdout is not a terminal under pytest, so nothing should be shown, and
    # the size should not require a terminal either.
    out = tmp_path / 'x.png'
    stdout = run_main(monkeypatch, capsysbinary, ['-w', str(out), 'CCO'])
    assert stdout == b''
    assert out.read_bytes().startswith(b'\x89PNG')


def test_main_write_multiple(monkeypatch, capsysbinary, tmp_path):
    out = tmp_path / 'x.png'
    run_main(monkeypatch, capsysbinary,
             ['-w', str(out), '-n', '2-3', 'tests/test.sdf'])
    assert sorted(p.name for p in tmp_path.iterdir()) == ['x-1.png', 'x-2.png']


def test_main_write_grid(monkeypatch, capsysbinary, tmp_path):
    out = tmp_path / 'x.png'
    run_main(monkeypatch, capsysbinary,
             ['-w', str(out), '--all', '--cols', '2', 'tests/test.sdf'])
    assert [p.name for p in tmp_path.iterdir()] == ['x.png']


def test_main_not_silent(monkeypatch, capsysbinary):
    stdout = run_main(monkeypatch, capsysbinary,
                      ['--no-silent', '-x', '100', 'C'])
    assert stdout.startswith(b'\033_G')
