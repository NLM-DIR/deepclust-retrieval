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

import scripts.deepclust.providers.img.jgi_token_refresh as refresh
def token(expiry):
    payload=dict(iss=refresh.source_setting(refresh.__file__,'issuer'),
                 azp=refresh.source_setting(refresh.__file__,'client_id'),exp=expiry)
    return 'fixture.'+base64.urlsafe_b64encode(json.dumps(payload).encode()).decode().rstrip('=')+'.fixture'


class TokenRefreshTests(unittest.TestCase):


    def test_download_accepts_oauth_and_legacy_files(self):
        from scripts.deepclust.providers.img.manage_img_restoration import authenticate
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'credentials'
            for value in ['fixture', 'Bearer fixture', json.dumps(
                    dict(access_token='fixture', refresh_token='private', id_token='private-id'), indent=2)]:
                path.write_text(value)
                self.assertEqual(authenticate(path), {'Authorization':'Bearer fixture', 'Accept':'application/json'})
            for value in ['{}', '{"access_token":null}', 'token\nAnother: header', '{"refresh_token":"private"}']:
                path.write_text(value)
                with self.assertRaises(ValueError): authenticate(path)

    def test_full_json_rotation_preserves_rotated_refresh_token(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'credentials'
            old = dict(access_token=token(time.time()+100), refresh_token='old')
            new = dict(access_token=token(time.time()+7200), refresh_token='rotated')
            path.write_text(json.dumps(old))
            response = Mock(status_code=200); response.json.return_value = new
            with patch.object(refresh.requests, 'post') as post:
                post.return_value.__enter__.return_value = response
                refresh.renew(path,path,300)
                self.assertEqual(post.call_args.kwargs['data']['refresh_token'],'old')
            self.assertEqual(json.loads(path.read_text()),new)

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

    def test_upload_does_not_revert_rotation_after_restart(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);state=root/'state';access=root/'access';seed=root/'seed'
            old=dict(access_token=token(time.time()+3600),refresh_token='old')
            seed.write_text(json.dumps(old))
            self.assertEqual(refresh.import_response(seed,state,access),'activated')
            new=dict(access_token=token(time.time()+7200),refresh_token='rotated')
            state.write_text(json.dumps(new));access.write_text(new['access_token'])
            self.assertEqual(refresh.import_response(seed,state,access),'unchanged')
            Path(str(state)+'.imported.json').unlink()
            self.assertEqual(refresh.import_response(seed,state,access),'older_upload_ignored')
            self.assertEqual(json.loads(state.read_text()),new)
            self.assertEqual(access.read_text(),new['access_token'])

    def test_invalid_upload_preserves_active_credentials(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);state=root/'state';access=root/'access';seed=root/'seed'
            state.write_text('retained-state');access.write_text('retained-access')
            for value in ['{',json.dumps(dict(access_token=token(0),refresh_token='expired'))]:
                seed.write_text(value)
                with self.assertRaises(ValueError):refresh.import_response(seed,state,access)
                self.assertEqual(state.read_text(),'retained-state')
                self.assertEqual(access.read_text(),'retained-access')


if __name__=='__main__':unittest.main()
