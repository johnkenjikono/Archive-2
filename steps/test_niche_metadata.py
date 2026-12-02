"""Run from the repo root: python -m unittest steps.test_niche_metadata
The anthropic module is replaced in every test, so nothing is sent to Claude."""
import contextlib
import io
import json
import sys
import types
import unittest
from unittest import mock

from steps import niche_metadata
from steps.niche_metadata import label_with_claude

# Ten distinct metadata records, as run_niche_analysis hands them over.
KEYS = [(("isolation_source", f"source {i}"),) for i in range(10)]


def label(labeled, requests):
    """(labels, what was printed) from label_with_claude on KEYS, with the anthropic module replaced.
    Claude labels the lines whose ids labeled(request number, ids) returns, and the numbered lines each
    request held are appended to requests."""
    def create(**request):
        lines = request["messages"][0]["content"].rsplit("\n\n", 1)[1].splitlines()
        requests.append(lines)
        ids = labeled(len(requests), [int(line.split(":")[0]) for line in lines])
        text = json.dumps({"labels": [{"id": i, "host": "Human", "niche": "blood "} for i in ids]})
        return types.SimpleNamespace(stop_reason="end_turn", content=[types.SimpleNamespace(type="text", text=text)])

    client = types.SimpleNamespace(beta=types.SimpleNamespace(messages=types.SimpleNamespace(create=create)))
    anthropic = types.SimpleNamespace(Anthropic=lambda: client)
    with mock.patch.dict(sys.modules, {"anthropic": anthropic}), contextlib.redirect_stdout(io.StringIO()) as log:
        return label_with_claude("Test species", KEYS), log.getvalue()


def even(ids):
    return [i for i in ids if i % 2 == 0]


class PartialAnswerTest(unittest.TestCase):
    """An answer may leave lines out. Their records became 'unknown' without a word."""

    def test_lines_left_out_of_an_answer_are_asked_for_again(self):
        requests = []
        labels, log = label(lambda n, ids: even(ids) if n == 1 else ids, requests)
        self.assertEqual(labels, {key: ("human", "blood") for key in KEYS})
        again = [f"{i}: isolation_source=source {source}" for i, source in enumerate((1, 3, 5, 7, 9))]
        self.assertEqual(requests[1:], [again])  # one more request, for the five lines left out and nothing else
        self.assertNotIn("Warning", log)

    def test_records_still_without_a_label_are_reported(self):
        requests = []
        labels, log = label(lambda n, ids: even(ids), requests)
        # Sources 1, 3, 5, 7 and 9 are asked for once more, as lines 0-4; lines 1 and 3 (sources 3 and 7) get no answer.
        self.assertEqual(sorted(set(KEYS) - set(labels)), [KEYS[3], KEYS[7]])
        self.assertEqual(len(requests), 2)  # asked twice, not until they are all labelled
        self.assertRegex(log, r"Warning: .*\b2 of 10\b")

    def test_an_empty_answer_is_reported(self):
        requests = []
        labels, log = label(lambda n, ids: [], requests)
        self.assertEqual(labels, {})
        self.assertEqual(len(requests), 2)
        self.assertRegex(log, r"Warning: .*\b10 of 10\b")

    def test_each_request_is_asked_again_for_its_own_lines(self):
        requests = []
        with mock.patch.object(niche_metadata, "CHUNK", 4):  # KEYS in three requests: 4, 4 and 2 lines
            labels, log = label(lambda n, ids: ids[1:] if n <= 3 else ids, requests)
        self.assertEqual(labels, {key: ("human", "blood") for key in KEYS})
        self.assertEqual(requests[3:], [[f"0: isolation_source=source {source}"] for source in (0, 4, 8)])
        self.assertNotIn("Warning", log)


class RefusalTest(unittest.TestCase):
    """A refusal partway through cost the labels of every request before it, and a refusal on a re-run
    replaced the labels an earlier run had paid for with 'unknown'."""

    def test_a_refused_request_keeps_the_labels_of_the_others(self):
        def create(**request):
            if "source 5" in request["messages"][0]["content"]:
                return types.SimpleNamespace(stop_reason="refusal", content=[])
            lines = request["messages"][0]["content"].rsplit("\n\n", 1)[1].splitlines()
            text = json.dumps({"labels": [{"id": i, "host": "human", "niche": "blood"} for i in range(len(lines))]})
            return types.SimpleNamespace(stop_reason="end_turn", content=[types.SimpleNamespace(type="text", text=text)])
        client = types.SimpleNamespace(beta=types.SimpleNamespace(messages=types.SimpleNamespace(create=create)))
        with mock.patch.dict(sys.modules, {"anthropic": types.SimpleNamespace(Anthropic=lambda: client)}), \
                mock.patch.object(niche_metadata, "CHUNK", 4), contextlib.redirect_stdout(io.StringIO()), \
                self.assertRaises(niche_metadata.ClaudeRefused) as refused:
            label_with_claude("Test species", KEYS)
        # KEYS 4-7 were in the refused request; the requests before and after it are kept.
        self.assertEqual(sorted(refused.exception.labels), sorted(KEYS[:4] + KEYS[8:]))

    def test_a_refusal_on_a_rerun_keeps_the_earlier_runs_labels(self):
        import csv
        import tempfile
        from pathlib import Path
        eco = {f"GCA_{i}": str(1 + i % 2) for i in range(6)}
        meta = {a: {"isolation_source": f"source {a}"} for a in eco}
        def answer(species, keys):
            return {k: ("cattle", "blood") for k in keys}
        def refuse(species, keys):
            raise niche_metadata.ClaudeRefused("Claude declined", {keys[0]: ("pig", "skin")})
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            with open(Path(tmp) / "ecotype_membership.csv", "w", newline="") as f:
                csv.writer(f).writerows([["file", "ecotype", "taxon"], *(["full_core_genome_results.xml", e, a] for a, e in eco.items())])
            niche_metadata.run_niche_analysis(tmp, "X", labeler=answer, fetcher=lambda accs: meta)
            niche_metadata.run_niche_analysis(tmp, "X", labeler=refuse, fetcher=lambda accs: meta)
            rows = list(csv.DictReader(open(Path(tmp) / "genome_metadata.csv")))
        self.assertEqual([(r["host"], r["niche"]) for r in rows], [("pig", "skin")] + [("cattle", "blood")] * 5)


if __name__ == "__main__":
    unittest.main()
