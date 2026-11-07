"""Refresh rotation is durable and access-token publication preserves credentials."""
import base64
import json
from pathlib import Path
import sys
import subprocess
import tempfile
import time
import unittest
from unittest.mock import Mock,patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
import jgi_token_refresh as refresh


def token(expiry):
    payload=dict(iss=refresh.source_setting(refresh.__file__,'issuer'),
                 azp=refresh.source_setting(refresh.__file__,'client_id'),exp=expiry)
    return 'fixture.'+base64.urlsafe_b64encode(json.dumps(payload).encode()).decode().rstrip('=')+'.fixture'


class TokenRefreshTests(unittest.TestCase):
    def test_rotation_persisted_and_published_privately(self):
        with tempfile.TemporaryDirectory() as directory:
            state=Path(directory)/'state';access=Path(directory)/'access'
            state.write_text(json.dumps(dict(access_token=token(0),refresh_token='old-fixture')))
            new=dict(access_token=token(time.time()+3600),refresh_token='rotated-fixture')
            response=Mock(status_code=200);response.json.return_value=new
            response.__enter__=Mock(return_value=response);response.__exit__=Mock(return_value=False)
            with patch.object(refresh.requests,'post',return_value=response) as post:
                refresh.renew(state,access,300)
                self.assertEqual(json.loads(state.read_text()),new)
                self.assertEqual(access.read_text().strip(),new['access_token'])
                self.assertEqual(state.stat().st_mode&0o777,0o600)
                self.assertEqual(access.stat().st_mode&0o777,0o600)
                self.assertEqual(post.call_args.kwargs['data']['refresh_token'],'old-fixture')
                # Crash recovery republishes from persisted state without a refresh.
                access.unlink();refresh.renew(state,access,300);post.assert_called_once()

    def test_rejected_renewal_keeps_original_files(self):
        with tempfile.TemporaryDirectory() as directory:
            state=Path(directory)/'state';access=Path(directory)/'access'
            original=json.dumps(dict(access_token=token(0),refresh_token='private-fixture'))
            state.write_text(original);access.write_text('retained-fixture')
            response=Mock(status_code=400)
            response.__enter__=Mock(return_value=response);response.__exit__=Mock(return_value=False)
            with patch.object(refresh.requests,'post',return_value=response):
                with self.assertRaises(refresh.LoginRequired) as caught:refresh.renew(state,access,300)
            self.assertNotIn('private-fixture',str(caught.exception))
            self.assertEqual(state.read_text(),original)
            self.assertEqual(access.read_text(),'retained-fixture')

    def test_access_token_alone_is_not_refreshable(self):
        with self.assertRaisesRegex(ValueError,'refresh_token'):
            refresh.validate(dict(access_token=token(time.time()+3600)))

    def test_refresh_deadline_can_precede_access_deadline(self):
        bundle=dict(access_token=token(time.time()+43200),refresh_token=token(time.time()+28800))
        self.assertAlmostEqual(refresh.renewal_deadline(bundle,refresh.validate(bundle)),
                               refresh.claims(bundle['refresh_token'])['exp'])

    def test_manual_access_replacement_is_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            state=Path(directory)/'state';access=Path(directory)/'access'
            state.write_text(json.dumps(dict(access_token=token(time.time()+3600),refresh_token='fixture')))
            access.write_text('manual-replacement-fixture')
            with patch.object(refresh.requests,'post') as post:
                with self.assertRaisesRegex(refresh.LoginRequired,'changed outside'):
                    refresh.renew(state,access,300)
                post.assert_not_called()
            self.assertEqual(access.read_text(),'manual-replacement-fixture')

    def test_manual_replacement_during_network_request_is_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            state=Path(directory)/'state';access=Path(directory)/'access'
            old=token(0)
            state.write_text(json.dumps(dict(access_token=old,refresh_token='fixture')))
            access.write_text(old)
            response=Mock(status_code=200)
            response.__enter__=Mock(return_value=response);response.__exit__=Mock(return_value=False)
            def changed():
                access.write_text('manual-during-request')
                return dict(access_token=token(time.time()+3600),refresh_token='rotated-fixture')
            response.json.side_effect=changed
            with patch.object(refresh.requests,'post',return_value=response):
                with self.assertRaisesRegex(refresh.LoginRequired,'during renewal'):
                    refresh.renew(state,access,300)
            self.assertEqual(access.read_text(),'manual-during-request')
            self.assertEqual(json.loads(state.read_text())['refresh_token'],'rotated-fixture')

    def test_explicit_import_updates_matching_state_and_access(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);state=root/'state';access=root/'access';seed=root/'seed'
            bundle=dict(access_token=token(time.time()+43200),refresh_token=token(time.time()+28800))
            seed.write_text(json.dumps(bundle));access.write_text('old-session')
            result=subprocess.run([sys.executable,refresh.__file__,'--state-file',str(state),
                                   '--token-file',str(access),'--import-response',str(seed)],capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertEqual(json.loads(state.read_text()),bundle)
            self.assertEqual(access.read_text().strip(),bundle['access_token'])


if __name__=='__main__':unittest.main()
