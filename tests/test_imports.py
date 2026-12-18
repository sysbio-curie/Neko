"""Importing NeKo must not contact providers or start their log sessions."""

import os
from pathlib import Path
import subprocess
import sys
import textwrap

import pytest


@pytest.mark.parametrize('module', [
    'neko',
    'neko.inputs',
    'neko.inputs._def',
    'neko.core.network',
    'neko._visual',
])
def test_import_is_offline_and_does_not_create_pypath_logs(module, tmp_path):
    env = {
        key: value for key, value in os.environ.items()
        if not key.startswith('OMNIPATH_') and key != 'PYPATH_LOG'
    }
    # Use fresh provider configuration and a clean working directory so caches
    # and user settings cannot hide import-time side effects.
    env.update({
        'HOME': str(tmp_path),
        'USERPROFILE': str(tmp_path),
        'XDG_CONFIG_HOME': str(tmp_path / 'config'),
        'XDG_CACHE_HOME': str(tmp_path / 'cache'),
    })
    script = textwrap.dedent('''\
        import importlib
        from pathlib import Path
        import sys

        class UnexpectedNetworkAccess(BaseException):
            pass

        def refuse_network(event, args):
            if event in {
                'socket.connect', 'socket.getaddrinfo',
                'socket.gethostbyname', 'socket.gethostbyaddr',
            }:
                raise UnexpectedNetworkAccess(
                    f'Network access during import: {event} {args}'
                )

        sys.addaudithook(refuse_network)
        sys.path.insert(0, sys.argv[1])
        importlib.import_module(sys.argv[2])
        assert 'omnipath' not in sys.modules
        assert 'pypath_common' not in sys.modules
        assert not list(Path.cwd().rglob('pypath_log'))
    ''')
    result = subprocess.run(
        [sys.executable, '-c', script,
         str(Path(__file__).resolve().parents[1]), module],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
    )

    assert result.returncode == 0, result.stdout + result.stderr
