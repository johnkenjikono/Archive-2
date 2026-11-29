"""Run from the repo root: python -m unittest steps.test_papers
urlopen and the anthropic module are replaced in every test, so nothing is sent to NCBI or Claude."""
import contextlib
import io
import json
import os
import re
import sys
import types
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


def answer(tool, **fields):
    """The JSON body of an E-utilities answer."""
    return json.dumps({"header": {"type": tool, "version": "0.3"}, **fields}).encode()


# One BioProject (uid 101, PRJNA1) with one linked paper, and the answer of a search backend that failed.
ESEARCH = answer("esearch", esearchresult={"count": "1", "retmax": "1", "retstart": "0", "idlist": ["101"]})
ESUMMARY = answer("esummary", result={"uids": ["101"], "101": {"uid": "101", "project_acc": "PRJNA1",
                                                               "project_title": "A study"}})
ELINK = answer("elink", linksets=[{"dbfrom": "bioproject", "ids": ["101"], "linksetdbs": [
    {"dbto": "pubmed", "linkname": "bioproject_pubmed", "links": ["555"]}]}])
SEARCH_FAILED = answer("esearch", esearchresult={"ERROR": "Search Backend failed: read request has timed out"})


class FakeNcbi:
    """Stands in for urlopen: each E-utility answers with its bodies in turn, and with the last one from then on."""

    def __init__(self, **bodies):
        self.bodies = {"esearch": [ESEARCH], "esummary": [ESUMMARY], "elink": [ELINK], **bodies}
        self.requests = []

    def __call__(self, url, data=None, timeout=None):
        tool = url.rsplit("/", 1)[1].removesuffix(".fcgi")
        self.requests.append(tool)
        bodies = self.bodies[tool]
        return FakeResponse(bodies.pop(0) if len(bodies) > 1 else bodies[0])


class ErrorBodyTest(unittest.TestCase):
    """NCBI can answer HTTP 200 with an error where the result should be. That is retried like a server
    error; it used to end the paper lookup with KeyError: 'idlist' at the first such answer."""

    def fetch(self, **bodies):
        """(BioProjects found, the E-utilities asked in order, pauses taken) with NCBI answering as in bodies."""
        ncbi = FakeNcbi(**bodies)
        with mock.patch.object(papers.urllib.request, "urlopen", ncbi), \
                mock.patch.object(papers.time, "sleep") as sleep:
            try:
                found = papers.fetch_bioproject_papers({"PRJNA1"})
            finally:
                self.requests, self.pauses = ncbi.requests, [call.args[0] for call in sleep.call_args_list]
        return found

    def test_a_failed_search_backend_is_asked_again(self):
        self.assertEqual(self.fetch(esearch=[SEARCH_FAILED, ESEARCH]), {"PRJNA1": ("A study", ["555"])})
        self.assertEqual(self.requests, ["esearch", "esearch", "esummary", "elink"])
        self.assertIn(1, self.pauses)  # the backoff before the second try

    def test_a_page_that_is_not_json_is_asked_again(self):
        page = b"<html><body><h1>Service unavailable!</h1></body></html>"
        self.assertEqual(self.fetch(esearch=[page, ESEARCH]), {"PRJNA1": ("A study", ["555"])})

    def test_a_summary_without_its_result_is_asked_again(self):
        failed = answer("esummary", esummaryresult=["Unable to obtain query #1"])
        self.assertEqual(self.fetch(esummary=[failed, ESUMMARY]), {"PRJNA1": ("A study", ["555"])})
        self.assertEqual(self.requests, ["esearch", "esummary", "esummary", "elink"])

    def test_an_error_that_stays_is_raised_with_what_ncbi_said(self):
        with self.assertRaisesRegex(RuntimeError, "Search Backend failed: read request has timed out"):
            self.fetch(esearch=[SEARCH_FAILED])
        self.assertEqual(self.requests, ["esearch"] * papers.RETRIES)


def claude_response(text, stop_reason="end_turn"):
    return types.SimpleNamespace(stop_reason=stop_reason, content=[types.SimpleNamespace(type="text", text=text)])


def fake_anthropic(create):
    """Stands in for the anthropic module: every client.beta.messages.create(**request) is create(**request)."""
    client = types.SimpleNamespace(beta=types.SimpleNamespace(messages=types.SimpleNamespace(create=create)))
    return types.SimpleNamespace(Anthropic=lambda: client)


class SummariesTest(unittest.TestCase):
    """60 papers take three requests. When the third fails, the 50 summaries already returned are kept;
    they used to be dropped with it, leaving papers.csv with none."""

    PAPERS = {str(pmid): {"title": f"Paper {pmid}", "abstract": "What it did."} for pmid in range(1000, 1060)}

    def summarize(self, third_request):
        """(summaries, what was printed) when Claude answers two requests and the third ends in third_request()."""
        requests = []

        def create(**request):
            requests.append(request)
            if len(requests) == 3:
                return third_request()
            pmids = re.findall(r"^PMID (\d+)$", request["messages"][0]["content"], flags=re.MULTILINE)
            return claude_response(json.dumps({"summaries": [{"pmid": p, "summary": f"About {p}. "} for p in pmids]}))

        with mock.patch.dict(sys.modules, {"anthropic": fake_anthropic(create)}), \
                contextlib.redirect_stdout(io.StringIO()) as log:
            return papers.summarize_with_claude("Test species", self.PAPERS), log.getvalue()

    def test_a_failed_request_keeps_the_summaries_already_returned(self):
        def rate_limited():  # what the SDK raises once its own retries are used up
            raise ConnectionError("429 rate_limit_error")

        summaries, log = self.summarize(rate_limited)
        self.assertEqual(summaries, {str(pmid): f"About {pmid}." for pmid in range(1000, 1050)})
        self.assertRegex(log, r"Warning: .*50 of 60.*429 rate_limit_error")

    def test_a_request_that_stops_early_keeps_them_too(self):
        summaries, log = self.summarize(lambda: claude_response("", stop_reason="refusal"))
        self.assertEqual(sorted(summaries), [str(pmid) for pmid in range(1000, 1050)])
        self.assertRegex(log, r"Warning: .*50 of 60.*refusal")


if __name__ == "__main__":
    unittest.main()
