#!/usr/bin/env python3
"""Run small primary-generator integration checks (requires uproot and numpy)."""

from pathlib import Path
import argparse
import subprocess
import tempfile

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
ROW = '700 0.04 0.2 200 0.05 1.5 100 0.06 -1.0\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, default=REPO / 'build/PRadSim')
    args = parser.parse_args()
    binary = args.binary.resolve()
    with tempfile.TemporaryDirectory(prefix='pradsim-generator-') as tmp:
        root = Path(tmp)

        def run(name, geometry='x17', event_type='x17', rows=ROW, count=1, extra=(), tail=()):
            wd = root / name
            wd.mkdir()
            (wd / 'output').mkdir()
            (wd / 'database').symlink_to(REPO / 'database', target_is_directory=True)
            (wd / 'events.dat').write_text(rows)
            commands = [f'/pradsim/det/config {geometry}',
                        '/pradsim/det/target/material hydrogen',
                        '/pradsim/det/target/halfl 0.0005 mm',
                        '/pradsim/gun/type file', f'/pradsim/gun/evtype {event_type}',
                        '/pradsim/gun/path events.dat', *extra,
                        '/run/initialize', f'/run/beamOn {count}', *tail]
            (wd / 'run.mac').write_text('\n'.join(commands) + '\n')
            result = subprocess.run([str(binary), '--seed=12345', 'run.mac'], cwd=wd,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
            assert result.returncode == 0, result.stdout[-4000:]
            with uproot.open(wd / 'output/simrun_1.root',
                             handler=uproot.source.file.MemmapSource,
                             decompression_executor=uproot.TrivialExecutor(),
                             interpretation_executor=uproot.TrivialExecutor()) as f:
                tree = f['T']
                # Duplicate branch names would indicate an unsafe generator switch.
                assert len(tree.keys()) == len(set(tree.keys())), tree.keys()
                data = {b: tree[b].array().to_list() for b in tree.keys() if b.startswith('GUN.')}
            return data, result.stdout

        for event_type, pids, masses in [('x17', [11, 11, -11], [.51099895] * 3),
                                         ('x17gg', [11, 22, 22], [.51099895, 0, 0])]:
            for geometry in ['x17', 'prad2']:
                d, log = run(event_type + '_' + geometry, geometry=geometry, event_type=event_type,
                             rows='# E/theta/phi triplets\n' + ROW * 2,
                             count=2, extra=['/pradsim/det/z/target -42 mm'])
                assert 'Exception' not in log, log[-4000:]
                assert d['GUN.PID'] == [pids] * 2, d
                for key, expected in [('E', [700, 200, 100]), ('Theta', [.04, .05, .06]),
                                      ('Phi', [.2, 1.5, -1.0])]:
                    np.testing.assert_allclose(d['GUN.' + key], [expected] * 2, atol=1e-12)
                np.testing.assert_allclose(d['GUN.P'],
                                          np.sqrt(np.array(d['GUN.E']) ** 2 - np.array(masses) ** 2),
                                          atol=1e-7)
                for axis in 'XYZ':
                    for coordinates in d['GUN.' + axis]:
                        assert len(set(coordinates)) == 1, coordinates
                assert np.max(np.abs(d['GUN.Z'])) <= .0005, d['GUN.Z']
                print('PASS particles, kinematics and shared target-relative vertex:', event_type, geometry)

        # Photons below the electron rest energy are valid and retain P = E.
        d, log = run('soft_photons', event_type='x17gg',
                     rows=ROW.replace('200', '0.1').replace('100', '0.2'))
        assert 'Exception' not in log, log[-4000:]
        assert d['GUN.PID'] == [[11, 22, 22]], d
        np.testing.assert_allclose(d['GUN.P'][0][1:], [.1, .2], atol=1e-12)
        print('PASS positive sub-MeV photon energies')

        d, log = run('channel_switch', rows=ROW, tail=['/pradsim/gun/evtype x17gg', '/run/beamOn 1'])
        assert 'Exception' not in log, log[-4000:]
        assert d['GUN.PID'] == [[11, 11, -11], [11, 22, 22]], d
        print('PASS between-run X17 decay-channel switch')

        for event_type, expected in [('elastic', [11, 22]), ('moller', [11, 11, 22])]:
            d, _ = run(event_type, event_type=event_type)
            assert d['GUN.PID'] == [expected], d
            print('PASS PRad format on X17 geometry:', event_type)

        # Reconfigure a live action from file signal to a positron point source.
        d, log = run('switch', tail=['/pradsim/gun/type point', '/pradsim/gun/evtype elastic',
                                    '/pradsim/gun/gunpid e+', '/pradsim/gun/pos 1 2 -2000 mm',
                                    '/pradsim/gun/ebeam 50 MeV', '/run/beamOn 1'])
        assert d['GUN.PID'] == [[11, 11, -11], [-11]], (d, log[-4000:])
        np.testing.assert_allclose(d['GUN.X'][1], [-1])
        np.testing.assert_allclose(d['GUN.Y'][1], [2])
        np.testing.assert_allclose(d['GUN.Z'][1], [-2000 + 1280.942])
        print('PASS between-run generator switch and reflected point-source output')

        for name, kwargs, diagnostic in [
            ('eof', {'count': 2}, 'EventEOF'),
            ('columns', {'rows': '1 2 3\n'}, 'X17Input'),
            ('energy', {'rows': ROW.replace('700', '0.1')}, 'X17Kinematics'),
            ('numeric', {'rows': ROW.replace('0.04', 'invalid')}, 'X17Input'),
            ('nan', {'rows': ROW.replace('0.04', 'nan')}, 'X17Kinematics'),
            ('angle', {'rows': ROW.replace('0.04', '4.0')}, 'X17Kinematics'),
            ('mode', {'extra': ['/pradsim/gun/type ring']}, 'GeneratorMode'),
            ('gg_zero', {'event_type': 'x17gg', 'rows': ROW.replace('200', '0')}, 'X17Kinematics'),
            ('gg_negative', {'event_type': 'x17gg', 'rows': ROW.replace('100', '-1')}, 'X17Kinematics'),
            ('gg_mode', {'event_type': 'x17gg', 'extra': ['/pradsim/gun/type ring']}, 'GeneratorMode'),
        ]:
            _, log = run(name, **kwargs)
            assert diagnostic in log, log[-4000:]
            print('PASS rejected invalid input/mode:', name)


if __name__ == '__main__':
    main()
