"""Unit and integration tests for Taris NOMAD schema, parser, bundler, REST client, and CLI."""

from __future__ import annotations

import contextlib
from http.server import BaseHTTPRequestHandler, HTTPServer
import io
import json
import pathlib
import tempfile
import threading
import unittest
import zipfile

import numpy as np

import taris
from taris.cli import main as cli_main
from taris.io import hdf5 as hdf5_io
from taris.io import nomad as nomad_io


def _has_h5py() -> bool:
    try:
        import h5py  # noqa: F401
        return True
    except ImportError:
        return False


class TestNomadSchemaAndParser(unittest.TestCase):
    def test_schema_yaml_valid_and_plotly_pointers_resolve(self) -> None:
        import yaml

        raw = nomad_io.render_nomad_schema_yaml()
        doc = yaml.safe_load(raw)
        self.assertIn("definitions", doc)
        sections = doc["definitions"]["sections"]
        self.assertIn("TarisCalculation", sections)
        calc = sections["TarisCalculation"]
        self.assertIn("nomad.datamodel.data.EntryData", calc["base_sections"])
        self.assertIn("nomad.datamodel.metainfo.plot.PlotSection", calc["base_sections"])

        sub_sections = calc["sub_sections"]
        for req in ("inputs", "structure", "muffintin", "t_matrix", "radial_integrals", "ml_descriptors"):
            self.assertIn(req, sub_sections)

        # Every '#subsection/quantity' pointer in Plotly annotations must resolve cleanly
        plots = calc["m_annotations"]["plotly_graph_object"]
        self.assertGreaterEqual(len(plots), 3)
        for p in plots:
            for trace in p["data"]:
                for axis_key in ("x", "y"):
                    ref = trace[axis_key]
                    self.assertTrue(ref.startswith("#"))
                    sub_name, qty_name = ref[1:].split("/", 1)
                    self.assertIn(sub_name, sub_sections)
                    target_sec = sub_sections[sub_name]["section"]
                    self.assertIn(qty_name, sections[target_sec]["quantities"])

    @unittest.skipUnless(_has_h5py(), "h5py not installed")
    def test_hdf5_parser_roundtrip_with_empty_spheres_and_descriptors(self) -> None:
        base_cl = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")
        cl = taris.surface.add_empty_spheres(base_cl, r_min=0.4, max_empty_spheres=1)
        n_es_added = int(np.sum(cl.atomic_numbers == 0))
        self.assertGreaterEqual(n_es_added, 1)
        cfg = taris.TarisConfig.for_ped(level="2p", xc="hl", relativistic="sr", backend="cpu", precision="fp64")
        res = taris.Calculator(config=cfg).calculate(cl, [100.0, 200.0, 400.0], level="2p")

        with tempfile.TemporaryDirectory() as td:
            td_p = pathlib.Path(td)
            h5_path = td_p / "cu_es_test.h5"
            hdf5_io.save_hdf5(res, h5_path, include_descriptors=True, include_potentials=True)

            parser = nomad_io.TarisNomadParser()
            self.assertTrue(parser.is_mainfile(h5_path))

            # Non-Taris file must be rejected cleanly
            bad_path = td_p / "not_taris.h5"
            bad_path.write_text("not hdf5", encoding="utf-8")
            self.assertFalse(parser.is_mainfile(bad_path))

            out_dict: dict = {}
            parsed = parser.parse(h5_path, archive=out_dict)
            self.assertEqual(parsed, out_dict)

            d = parsed["data"]
            self.assertEqual(d["m_def"], nomad_io.DEFAULT_SCHEMA_REF)
            self.assertEqual(d["program_name"], "Taris")
            self.assertEqual(d["inputs"]["spectroscopy"], "PED")
            self.assertEqual(d["inputs"]["core_level"], "2p")
            self.assertEqual(d["structure"]["n_atoms"], cl.n_atoms)
            self.assertEqual(d["structure"]["n_empty_spheres"], n_es_added)
            self.assertIn("X", d["structure"]["chemical_symbols"])
            self.assertEqual(d["t_matrix"]["n_energies"], 3)
            self.assertEqual(len(d["t_matrix"]["t_real"]), 3)
            self.assertEqual(len(d["t_matrix"]["absorber_abs_t_l0"]), 3)
            self.assertIn("radial_integrals", d)
            self.assertEqual(len(d["radial_integrals"]["e1_abs_lplus"]), 3)
            self.assertEqual(d["ml_descriptors"]["n_features"], len(d["ml_descriptors"]["feature_vector"]))
            self.assertGreater(d["ml_descriptors"]["n_features"], 10)

    @unittest.skipUnless(_has_h5py(), "h5py not installed")
    def test_bundle_zip_and_cli_commands(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="1s")
        cfg_xas = taris.TarisConfig.for_xas(level="1s")
        cfg_xas.optical.imfp = "tpp2m"
        res = taris.Calculator(config=cfg_xas).calculate(cl, [60.0, 120.0], level="1s")
        with tempfile.TemporaryDirectory() as td:
            td_p = pathlib.Path(td)
            zip_path = td_p / "bundle.zip"
            manifest = nomad_io.build_nomad_upload_bundle(
                [("cu_xas_demo", res, "Cu 1s XAS with TPP-2M")],
                zip_path,
                bundle_title="Unit Test Bundle",
            )
            self.assertEqual(manifest["n_entries"], 1)
            self.assertTrue(zip_path.is_file())
            with zipfile.ZipFile(zip_path, "r") as zf:
                names = set(zf.namelist())
                self.assertIn(nomad_io.NOMAD_SCHEMA_FILENAME, names)
                self.assertIn("README_NOMAD.md", names)
                self.assertIn("cu_xas_demo.archive.json", names)
                self.assertIn("cu_xas_demo.h5", names)
                self.assertIn("cu_xas_demo.extxyz", names)
                arc = json.loads(zf.read("cu_xas_demo.archive.json").decode("utf-8"))
                self.assertEqual(arc["data"]["inputs"]["imfp_mode"], "tpp2m")
                self.assertEqual(arc["data"]["inputs"]["spectroscopy"], "XAS")

            # Test CLI: schema, parse, bundle
            schema_out = td_p / "out.schema.archive.yaml"
            h5_in = td_p / "cu_cli.h5"
            hdf5_io.save_hdf5(res, h5_in)
            arc_out = td_p / "cu_cli.archive.json"
            cli_zip = td_p / "cli_bundle.zip"
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli_main(["nomad", "schema", "-o", str(schema_out)]), 0)
                self.assertEqual(cli_main(["nomad", "parse", str(h5_in), "-o", str(arc_out)]), 0)
                self.assertEqual(cli_main(["nomad", "bundle", str(h5_in), "-o", str(cli_zip), "--compact"]), 0)
            self.assertTrue(schema_out.is_file())
            self.assertTrue(arc_out.is_file())
            self.assertTrue(cli_zip.is_file())
            arc_compact = json.loads(arc_out.read_text(encoding="utf-8"))
            self.assertIn("t_real", arc_compact["data"]["t_matrix"])
            with zipfile.ZipFile(cli_zip, "r") as zf:
                compact_data = json.loads(zf.read("cu_cli.archive.json").decode("utf-8"))["data"]
                self.assertNotIn("t_real", compact_data["t_matrix"])

    def test_upload_to_nomad_mock_rest_api(self) -> None:
        captured: dict = {"poll_count": 0, "published": False}

        class MockNomadHandler(BaseHTTPRequestHandler):
            def log_message(self, format, *args):  # noqa: A002
                pass

            def _send_json(self, code: int, obj: dict) -> None:
                raw = json.dumps(obj).encode("utf-8")
                self.send_response(code)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(raw)))
                self.end_headers()
                self.wfile.write(raw)

            def do_POST(self):  # noqa: N802
                captured["auth"] = self.headers.get("Authorization")
                length = int(self.headers.get("Content-Length", "0"))
                body = self.rfile.read(length)
                if self.path.startswith("/api/v1/uploads?") or self.path == "/api/v1/uploads":
                    captured["upload_path"] = self.path
                    captured["upload_bytes"] = len(body)
                    self._send_json(200, {"upload_id": "mock-upload-123", "process_running": True})
                    return
                if self.path == "/api/v1/uploads/mock-upload-123/action/publish":
                    captured["published"] = True
                    self._send_json(200, {"upload_id": "mock-upload-123", "published": True})
                    return
                self._send_json(404, {"detail": "not found"})

            def do_GET(self):  # noqa: N802
                if self.path == "/api/v1/uploads/mock-upload-123":
                    captured["poll_count"] += 1
                    running = captured["poll_count"] < 2
                    status = "RUNNING" if running else "SUCCESS"
                    self._send_json(200, {"data": {"upload_id": "mock-upload-123", "process_running": running, "process_status": status}})
                    return
                self._send_json(404, {"detail": "not found"})

        server = HTTPServer(("127.0.0.1", 0), MockNomadHandler)
        port = server.server_address[1]
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as td:
                zp = pathlib.Path(td) / "mock.zip"
                with zipfile.ZipFile(zp, "w") as zf:
                    zf.writestr("hello.txt", "world")
                # Missing token must fail loudly
                with self.assertRaises(ValueError):
                    nomad_io.upload_to_nomad(zp, token="", base_url=f"http://127.0.0.1:{port}/api/v1")

                res = nomad_io.upload_to_nomad(
                    zp,
                    token="secret-token-xyz",
                    base_url=f"http://127.0.0.1:{port}/api/v1",
                    upload_name="Taris Mock Upload",
                    publish=True,
                    wait=True,
                    poll_interval_s=0.05,
                    timeout_s=5.0,
                )
            self.assertEqual(res["upload_id"], "mock-upload-123")
            self.assertEqual(res["process_status"], "SUCCESS")
            self.assertTrue(res["published"])
            self.assertEqual(captured["auth"], "Bearer secret-token-xyz")
            self.assertIn("Taris+Mock+Upload", captured["upload_path"])
            self.assertGreater(captured["upload_bytes"], 0)
            self.assertEqual(captured["poll_count"], 2)
            self.assertTrue(captured["published"])
        finally:
            server.shutdown()
            server.server_close()


if __name__ == "__main__":
    unittest.main()
