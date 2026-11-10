"""Transient-error retries must be delayed, bounded and safe for cart mutations."""
from pathlib import Path
import sys
import unittest
from unittest.mock import Mock,patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/deepclust'))
from img_scaffold_web import ImgWeb
from img_request_retry import configure
from nucleotide_common import Unresolved
from prepare_img_scaffold_cart import upload_verified


class RetryTests(unittest.TestCase):
    def web(self):
        web=ImgWeb('https://example.org/img',None,(1,1),1,{},0)
        return configure(web,dict(retry_delays_seconds=[30,60,120]))

    def test_delayed_recovery_and_sanitized_retry_event(self):
        web=self.web();events=[];web.observer=events.append
        web._request_once=Mock(side_effect=[Unresolved('network_error','ReadTimeout'),('ok','url')])
        with patch('img_scaffold_web.time.sleep') as sleep:
            self.assertEqual(web.request('get','https://example.org/img?gene_oid=G&session=SECRET'),('ok','url'))
        sleep.assert_called_once_with(30)
        self.assertEqual(events[0]['error_detail'],'ReadTimeout')
        self.assertNotIn('SECRET',events[0]['url'])

    def test_retry_limit_and_no_authentication_retry(self):
        web=self.web();web._request_once=Mock(side_effect=Unresolved('service_unavailable','IMG returned HTTP 503'))
        with patch('img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('get','https://example.org/img')
        self.assertEqual(web._request_once.call_count,4)
        self.assertEqual([c.args[0] for c in sleep.call_args_list],[30,60,120])
        web._request_once=Mock(side_effect=Unresolved('browser_auth_required','Sign in'))
        with patch('img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('get','https://example.org/img')
            sleep.assert_not_called()

    def test_upload_is_not_blindly_reposted_but_export_is_retryable(self):
        web=self.web();web._request_once=Mock(side_effect=Unresolved('network_error','ConnectionError'))
        with patch('img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('post','https://example.org/img',[('_section_ScaffoldCart_uploadScaffoldCart','Upload')])
            sleep.assert_not_called()
        web._request_once=Mock(side_effect=[Unresolved('network_error','ReadTimeout'),('fasta','url')])
        with patch('img_scaffold_web.time.sleep') as sleep:
            self.assertEqual(web.request('post','https://example.org/img',[('_section_ScaffoldCart_exportFasta','Export')]),('fasta','url'))
            sleep.assert_called_once_with(30)

    def test_uncertain_upload_rechecks_then_sends_only_missing_ids(self):
        entries=[dict(taxon='1',scaffold='S1'),dict(taxon='1',scaffold='S2')]
        selected={'1|'+e['scaffold']:e for e in entries};report=Mock()
        with patch('prepare_img_scaffold_cart.prepare_cart',side_effect=[Unresolved('network_error','ReadTimeout'),None]) as upload,patch('prepare_img_scaffold_cart.cart_members',return_value={'1|S1'}),patch('prepare_img_scaffold_cart.time.sleep') as sleep:
            upload_verified(Mock(),selected,entries,[30],report)
        self.assertEqual(upload.call_count,2)
        self.assertEqual(upload.call_args_list[1].args[2],[entries[1]])
        sleep.assert_called_once_with(30)

    def test_delayed_cart_visibility_does_not_reupload(self):
        entries=[dict(taxon='1',scaffold='S1')]
        with patch('prepare_img_scaffold_cart.prepare_cart',side_effect=Unresolved('scaffold_not_in_cart')) as upload,patch('prepare_img_scaffold_cart.cart_members',return_value={'1|S1'}),patch('prepare_img_scaffold_cart.time.sleep'):
            upload_verified(Mock(),{'1|S1':entries[0]},entries,[30],Mock())
        self.assertEqual(upload.call_count,1)


if __name__=='__main__':unittest.main()
