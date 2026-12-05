import unittest
from scripts.inmarsat_d_codec import (
    VERIFIED_FRAMES_HEX, hex_to_bits160, bits160_to_hex, predict_tail, rs31_15_syndromes
)

class TestInmarsatDCodec(unittest.TestCase):
    def test_zero_tail_reconstruction_error_all_frames(self):
        for name, hx in VERIFIED_FRAMES_HEX.items():
            bits = hex_to_bits160(hx)
            pred = predict_tail(bits[:80])
            self.assertEqual(pred, bits[80:], f"Mismatch in {name}")
            self.assertEqual(bits160_to_hex(bits[:80] + pred), hx)

    def test_rs31_15_syndrome_vector_length(self):
        synd = rs31_15_syndromes([0] * 31)
        self.assertEqual(len(synd), 16)
        self.assertEqual(sum(synd), 0)

if __name__ == "__main__":
    unittest.main()
