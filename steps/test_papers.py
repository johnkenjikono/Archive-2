"""Run from the repo root: python -m unittest steps.test_papers
urlopen is replaced in every test, so nothing is sent to NCBI."""
import os
import unittest
import urllib.parse
from unittest import mock

from steps import papers


class FakeResponse:
    """What urlopen returns: a context manager whose read() gives the body."""

    def __init__(self, body):
        self.body = body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self):
        return self.body


class NcbiApiKeyTest(unittest.TestCase):
    def request(self, environment):
        """(form fields sent, pauses taken) for one E-utilities request with NCBI_API_KEY as in environment."""
        with mock.patch.dict(os.environ, environment), \
                mock.patch.object(papers.urllib.request, "urlopen", return_value=FakeResponse(b"{}")) as urlopen, \
                mock.patch.object(papers.time, "sleep") as sleep:
            if "NCBI_API_KEY" not in environment:
                os.environ.pop("NCBI_API_KEY", None)
            papers._eutils("esearch", db="pubmed", term="x")
        return (urllib.parse.parse_qs(urlopen.call_args.kwargs["data"].decode()),
                [call.args[0] for call in sleep.call_args_list])

    def test_the_key_is_read_when_the_request_is_made(self):
        """pipeline.py imports this module before it loads .env, so a key read at import was never the .env one."""
        fields, pauses = self.request({"NCBI_API_KEY": "key-from-dotenv"})
        self.assertEqual(fields.get("api_key"), ["key-from-dotenv"])
        self.assertEqual(pauses, [0.12])  # with a key NCBI allows 10 requests a second

    def test_without_a_key_none_is_sent(self):
        fields, pauses = self.request({})
        self.assertNotIn("api_key", fields)
        self.assertEqual(pauses, [0.4])


if __name__ == "__main__":
    unittest.main()
