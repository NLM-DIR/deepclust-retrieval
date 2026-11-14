"""Transient-error retries must be delayed, bounded and safe for mutations."""
from pathlib import Path
import sys
import unittest
from unittest.mock import Mock,patch

from scripts.deepclust.providers.img.img_scaffold_web import ImgWeb
from scripts.deepclust.providers.img.img_request_retry import configure
from scripts.deepclust.common.nucleotide_common import Unresolved


class RetryTests(unittest.TestCase):
    def web(self):
        web=ImgWeb('https://example.org/img',None,(1,1),1,{},0)
        return configure(web,dict(retry_delays_seconds=[30,60,120]))

    def test_delayed_recovery_and_sanitized_retry_event(self):
        web=self.web();events=[];web.observer=events.append
        web._request_once=Mock(side_effect=[Unresolved('network_error','ReadTimeout'),('ok','url')])
        with patch('scripts.deepclust.providers.img.img_scaffold_web.time.sleep') as sleep:
            self.assertEqual(web.request('get','https://example.org/img?gene_oid=G&session=SECRET'),('ok','url'))
        sleep.assert_called_once_with(30)
        self.assertEqual(events[0]['error_detail'],'ReadTimeout')
        self.assertNotIn('SECRET',events[0]['url'])

    def test_retry_limit_and_no_authentication_retry(self):
        web=self.web();web._request_once=Mock(side_effect=Unresolved('service_unavailable','IMG returned HTTP 503'))
        with patch('scripts.deepclust.providers.img.img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('get','https://example.org/img')
        self.assertEqual(web._request_once.call_count,4)
        self.assertEqual([c.args[0] for c in sleep.call_args_list],[30,60,120])
        web._request_once=Mock(side_effect=Unresolved('browser_auth_required','Sign in'))
        with patch('scripts.deepclust.providers.img.img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('get','https://example.org/img')
            sleep.assert_not_called()

    def test_mutation_is_not_blindly_reposted_but_export_is_retryable(self):
        web=self.web();web._request_once=Mock(side_effect=Unresolved('network_error','ConnectionError'))
        with patch('scripts.deepclust.providers.img.img_scaffold_web.time.sleep') as sleep:
            with self.assertRaises(Unresolved):web.request('post','https://example.org/img',[('_section_Test_modify','Modify')])
            sleep.assert_not_called()
        web._request_once=Mock(side_effect=[Unresolved('network_error','ReadTimeout'),('fasta','url')])
        with patch('scripts.deepclust.providers.img.img_scaffold_web.time.sleep') as sleep:
            self.assertEqual(web.request('post','https://example.org/img',[('_section_ScaffoldCart_exportFasta','Export')]),('fasta','url'))
            sleep.assert_called_once_with(30)




if __name__=='__main__':unittest.main()
