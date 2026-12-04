"""Synthetic, offline CLI/MCP taxonomy and codon-input parity.

Records, arbitrary TaxIds, counts and CDS strings are invented below; they are not
NCBI downloads, measured usage or expression evidence. Native CI supplies the
same-source executables. Standalone runs opt in through both environment vars.
No tests fetch from NCBI or build Rust. Inputs/outputs stay in temporary paths.
"""

import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

HOST = 4_000_000_001


@unittest.skipUnless(os.environ.get("GENTLE_CONTRACT_CLI") and os.environ.get("GENTLE_CONTRACT_MCP"),
                     "set both GENTLE_CONTRACT_CLI and GENTLE_CONTRACT_MCP to same-source binaries")
class TaxonomyCodonProcessTests(unittest.TestCase):
    def test_taxonomy_and_preparation_match_across_processes_without_project_writes(self):
        cli = str(Path(os.environ["GENTLE_CONTRACT_CLI"]).resolve())
        mcp = str(Path(os.environ["GENTLE_CONTRACT_MCP"]).resolve())
        with tempfile.TemporaryDirectory(prefix="gentle-taxonomy-parity-") as temp:
            root = Path(temp)
            state = root / "must not be created.json"

            def put(name, value):
                path = root / name
                raw = json.dumps(value, sort_keys=True).encode()
                path.write_bytes(raw)
                return path, "sha256:" + hashlib.sha256(raw).hexdigest()

            def run_cli(*args, success=True):
                process = subprocess.run([cli, "--state", str(state), *args], cwd=root,
                                         capture_output=True, text=True, timeout=90)
                if success:
                    self.assertEqual(process.returncode, 0, process.stderr)
                    return json.loads(process.stdout)
                self.assertNotEqual(process.returncode, 0)
                return process.stderr

            def call(method, params):
                request = {"jsonrpc": "2.0", "id": 1, "method": method, "params": params}
                body = json.dumps(request).encode()
                process = subprocess.run([mcp, "--state", str(state)], cwd=root,
                    input=f"Content-Length: {len(body)}\r\n\r\n".encode() + body,
                    capture_output=True, timeout=90)
                self.assertEqual(process.returncode, 0, process.stderr.decode(errors="replace"))
                header, response = process.stdout.split(b"\r\n\r\n", 1)
                self.assertEqual(int(header.split(b":", 1)[1]), len(response))
                return json.loads(response)["result"]

            def op(operation):
                response = call("tools/call", {"name": "op", "arguments": {
                    "confirm": True, "operation": operation}})
                self.assertFalse(response.get("isError"), response)
                return response["structuredContent"]["result"]

            path, digest = put("taxonomy's local snapshot.json", {"reports": [{"taxonomy": {
                "tax_id": HOST, "rank": "SPECIES", "current_scientific_name": {"name": "synthetic host"},
                "parents": [1, 99], "genetic_code": {"primary": {"id": 1, "name": "Standard"},
                    "mitochondrial": {"id": 2, "name": "Vertebrate Mitochondrial"}}}}], "total_count": 1})
            query = {"schema": "gentle.ncbi_taxonomy_query.v1", "query": str(HOST),
                     "snapshot": {"path": str(path), "snapshot_label": "invented test", "expected_sha256": digest}}
            request, _ = put("query's request.json", query)
            refused = call("tools/call", {"name": "op", "arguments": {
                "confirm": False, "operation": {"ResolveNcbiTaxonomy": {"request": query}}}})
            self.assertTrue(refused.get("isError"), refused)
            self.assertIn("confirm=true", refused["structuredContent"]["error"]["message"])
            actual = run_cli("taxonomy", "resolve", "@" + str(request))["result"]["ncbi_taxonomy"]
            self.assertEqual(actual, op({"ResolveNcbiTaxonomy": {"request": query}})["ncbi_taxonomy"])
            self.assertEqual(actual["status"], "resolved")
            self.assertEqual(actual["source"]["sha256"], digest)

            preparation = {"schema": "gentle.codon_optimization_preparation_request.v1",
                           "host": query, "compartment": "primary"}
            request, _ = put("preparation request.json", preparation)
            actual = run_cli("codon-optimization", "prepare", "@" + str(request))["result"]["codon_optimization_preparation"]
            self.assertEqual(actual, op({"PrepareCodonOptimization": {"request": preparation}})["codon_optimization_preparation"])
            self.assertEqual(actual["status"], "needs_usage_profile")

            profile = {"schema": "gentle.codon_usage_profile.v1", "tax_id": HOST,
                       "compartment": "primary", "genetic_code_id": 1,
                       "source": "invented uniform counts", "version": "test-1",
                       "derivation": "synthetic, not measured host usage",
                       "counts": {"".join(codon): 1 for codon in itertools.product("ACGT", repeat=3)}}
            profile_path, profile_digest = put("host counts.json", profile)
            preparation["usage_profile"] = {"path": str(profile_path), "expected_sha256": profile_digest}
            request, _ = put("preparation request.json", preparation)
            actual = run_cli("codon-optimization", "prepare", "@" + str(request))["result"]["codon_optimization_preparation"]
            self.assertEqual(actual, op({"PrepareCodonOptimization": {"request": preparation}})["codon_optimization_preparation"])
            self.assertEqual(actual["status"], "inputs_prepared")
            self.assertEqual(actual["usage"]["total_codons"], 64)
            self.assertEqual(len(actual["elongation_mapping"]), 64)
            self.assertFalse(actual["optimizer_available"])
            self.assertFalse(actual["optimization_performed"])

            profile["counts"]["AAA"] = 0
            large = 9_007_199_254_740_993
            profile["counts"]["AAG"] = large
            profile["derivation"] = "Invented uniform baseline with two counts replaced"
            _, changed_digest = put("host counts.json", profile)
            preparation["usage_profile"]["expected_sha256"] = changed_digest
            assessment = {
                "schema": "gentle.codon_usage_assessment_request.v1",
                "purpose": "synthetic_coding_insert",
                "target": {"kind": "inline_sequence", "sequence": "AAGATGAAAAAAATGTAAAAG"},
                "cds": {"start_0based": 3, "end_0based_exclusive": 18},
                "protein_sequence": "MKKM",
                "preparation": preparation,
            }
            request, _ = put("assessment's request.json", assessment)
            operation = {"AssessCodonUsage": {"request": assessment}}
            refused = call("tools/call", {"name": "op", "arguments": {
                "confirm": False, "operation": operation}})
            self.assertTrue(refused.get("isError"), refused)
            self.assertIn("confirm=true", refused["structuredContent"]["error"]["message"])
            actual = run_cli("codon-optimization", "assess", "@" + str(request))["result"]["codon_usage_assessment"]
            self.assertEqual(actual, op(operation)["codon_usage_assessment"])
            self.assertEqual(actual["schema"], "gentle.codon_usage_assessment.v1")
            self.assertEqual(actual["status"], "assessed")
            self.assertEqual(actual["profile"]["total_reference_codons"], str(large + 62))
            self.assertEqual(actual["profile"]["derivation"], profile["derivation"])
            self.assertEqual(actual["rows"], [
                {"codon": "AAA", "residue": "K", "cds_occurrences": 2, "reference_count": "0",
                 "reference_synonym_max_count": str(large), "reference_family_total": str(large)},
                {"codon": "ATG", "residue": "M", "cds_occurrences": 1, "reference_count": "1",
                 "reference_synonym_max_count": "1", "reference_family_total": "1"},
            ])
            self.assertTrue({"score", "weights", "cai", "output_sequence", "approval_digest"}.isdisjoint(actual))
            self.assertFalse(state.exists())

            run_cli("shell", f"sequence create --sequence-text {assessment['target']['sequence']} "
                    "--output-id synthetic --topology linear")
            before = state.read_bytes()
            assessment["target"] = {"kind": "loaded_sequence", "seq_id": "synthetic"}
            request, _ = put("loaded assessment.json", assessment)
            actual["source_seq_id"] = "synthetic"
            self.assertEqual(
                run_cli("codon-optimization", "assess", "@" + str(request))["result"]["codon_usage_assessment"],
                actual,
            )
            self.assertEqual(op(operation)["codon_usage_assessment"], actual)
            self.assertEqual(state.read_bytes(), before)

            profile["tax_id"] = HOST - 1
            _, changed_digest = put("host counts.json", profile)
            preparation["usage_profile"]["expected_sha256"] = changed_digest
            request, _ = put("preparation request.json", preparation)
            self.assertIn("does not match", run_cli("codon-optimization", "prepare", "@" + str(request), success=False))
            run_cli("taxonomy", "fetch", "0", success=False)
            paths = {path for tool in call("tools/list", {})["tools"] for path in tool.get("commandPaths", [])}
            self.assertTrue({"taxonomy resolve", "taxonomy fetch", "codon-optimization prepare",
                             "codon-optimization assess"}.issubset(paths))
            self.assertEqual(state.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
