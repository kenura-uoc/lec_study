import fitz  # PyMuPDF
import sys
import os

def extract_text(pdf_path, output_path):
    if not os.path.exists(pdf_path):
        print(f"File not found: {pdf_path}")
        return
    
    try:
        doc = fitz.open(pdf_path)
        with open(output_path, "w", encoding="utf-8") as f:
            for i, page in enumerate(doc):
                f.write(f"--- Page {i+1} ---\n")
                text = page.get_text()
                f.write(text + "\n")
        print(f"Successfully extracted text to {output_path}")
    except Exception as e:
        print(f"Error extracting text: {e}")

if __name__ == "__main__":
    if len(sys.argv) > 2:
        extract_text(sys.argv[1], sys.argv[2])
