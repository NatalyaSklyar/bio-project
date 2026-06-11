#!/usr/bin/env python3

from __future__ import annotations

from pathlib import Path

import gdown
import torch
from Bio import SeqIO
from transformers import BertForTokenClassification

from common import TOOLS_DIR, ZDNA_DIR, DEFAULT_GENOME_PATH, write_bed, write_tsv


MODEL_DIR = TOOLS_DIR / "zdnabert_hg_kouzine"
MODEL_ID = "1dAeAt5Gu2cadwDhbc7OnenUgDLHlUvkx"
TOKENIZER_FILES = {
    "config.json": "10sF8Ywktd96HqAL0CwvlZZUUGj05CGk5",
    "special_tokens_map.json": "16bT7HDv71aRwyh3gBUbKwign1mtyLD2d",
    "tokenizer_config.json": "1EE9goZ2JRSD8UTx501q71lGCk-CK3kqG",
    "vocab.txt": "1gZZdtAoDnDiLQqjQfGyuwt268Pe5sXW0",
}
THRESHOLD = 0.25
MIN_SEQUENCE_LENGTH = 8
BATCH_SIZE = 32


def main():
    ZDNA_DIR.mkdir(parents=True, exist_ok=True)
    prepare_model()
    model = BertForTokenClassification.from_pretrained(MODEL_DIR)
    vocab = load_vocab(MODEL_DIR / "vocab.txt")
    pad_id = vocab["[PAD]"]
    unk_id = vocab["[UNK]"]
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.to(device)
    model.eval()

    bed_rows = []
    summary_rows = []
    region_counter = 0

    for seq_record in SeqIO.parse(DEFAULT_GENOME_PATH, "fasta"):
        chrom = seq_record.id.split()[0]
        print(f"Processing {chrom}", flush=True)
        kmer_seq = seq2kmer(str(seq_record.seq).upper(), 6)
        if not kmer_seq:
            summary_rows.append((chrom, 0))
            continue

        seq_pieces = split_seq(kmer_seq)
        chrom_regions = []
        current_start = None
        current_end = None
        current_max_score = 0.0
        with torch.no_grad():
            indexed_pieces = list(enumerate(seq_pieces))
            total_batches = (len(indexed_pieces) + BATCH_SIZE - 1) // BATCH_SIZE
            for batch_index, chunk in enumerate(batched(indexed_pieces, BATCH_SIZE), start=1):
                piece_indexes = [item[0] for item in chunk]
                piece_seqs = [item[1] for item in chunk]
                input_ids, attention_mask = encode_batch(piece_seqs, vocab, pad_id, unk_id)
                encoded = {
                    "input_ids": input_ids.to(device),
                    "attention_mask": attention_mask.to(device),
                }
                outputs = model(**encoded).logits
                probs = torch.softmax(outputs, dim=-1)[:, :, 1].cpu().numpy()
                mask = encoded["attention_mask"].cpu().numpy()
                for piece_index, prob_row, mask_row in zip(piece_indexes, probs, mask):
                    scores = prob_row[mask_row.astype(bool)]
                    overlap = 0 if piece_index == 0 else 16
                    global_start = piece_index * (512 - 16) + overlap
                    for local_index, score in enumerate(scores[overlap:]):
                        global_index = global_start + local_index
                        if score > THRESHOLD:
                            if current_start is None:
                                current_start = global_index
                                current_end = global_index
                                current_max_score = float(score)
                            else:
                                current_end = global_index
                                current_max_score = max(current_max_score, float(score))
                        elif current_start is not None:
                            append_region(chrom_regions, current_start, current_end, current_max_score)
                            current_start = None
                            current_end = None
                            current_max_score = 0.0
                if batch_index % 1000 == 0:
                    print(f"  batches: {batch_index}/{total_batches}", flush=True)

        if current_start is not None:
            append_region(chrom_regions, current_start, current_end, current_max_score)

        chrom_count = 0
        for start, end, max_score in chrom_regions:
            if end - start - 5 <= MIN_SEQUENCE_LENGTH:
                continue
            chrom_count += 1
            region_counter += 1
            bed_rows.append((chrom, start, end, f"ZDNABERT_{region_counter:06d}", f"{max_score:.3f}", "."))

        summary_rows.append((chrom, chrom_count))
        print(f"  regions: {chrom_count}", flush=True)

    bed_path = ZDNA_DIR / "zdnabert_zdna.bed"
    summary_path = ZDNA_DIR / "zdnabert_summary.tsv"
    write_bed(bed_path, bed_rows)
    write_tsv(summary_path, ["chrom", "region_count"], summary_rows)
    print(f"Wrote {bed_path} and {summary_path}", flush=True)


def prepare_model() -> None:
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    model_file = MODEL_DIR / "pytorch_model.bin"
    if not model_file.exists():
        gdown.download(id=MODEL_ID, output=str(model_file), quiet=False)
    for filename, file_id in TOKENIZER_FILES.items():
        path = MODEL_DIR / filename
        if not path.exists():
            gdown.download(id=file_id, output=str(path), quiet=False)


def load_vocab(path: Path):
    vocab = {}
    with path.open() as handle:
        for index, line in enumerate(handle):
            token = line.strip()
            vocab[token] = index
    return vocab


def encode_batch(chunk, vocab, pad_id: int, unk_id: int):
    max_len = max(len(piece) for piece in chunk)
    input_ids = torch.full((len(chunk), max_len), pad_id, dtype=torch.long)
    attention_mask = torch.zeros((len(chunk), max_len), dtype=torch.long)
    for row_index, piece in enumerate(chunk):
        ids = [vocab.get(token, unk_id) for token in piece]
        input_ids[row_index, :len(ids)] = torch.tensor(ids, dtype=torch.long)
        attention_mask[row_index, :len(ids)] = 1
    return input_ids, attention_mask


def seq2kmer(seq: str, k: int):
    return [seq[i:i + k] for i in range(len(seq) + 1 - k)]


def split_seq(seq, length: int = 512, pad: int = 16):
    pieces = []
    for start in range(0, len(seq), length - pad):
        end = min(start + length, len(seq))
        pieces.append(seq[start:end])
    return pieces


def append_region(regions, start, end, max_score):
    if end is None:
        return
    regions.append((int(start), int(end) + 6, float(max_score)))


def batched(items, size: int):
    for start in range(0, len(items), size):
        yield items[start:start + size]


if __name__ == "__main__":
    main()
