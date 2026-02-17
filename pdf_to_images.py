import fitz  # PyMuPDF
import sys
import os

def pdf_to_images(pdf_path, output_dir):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    
    doc = fitz.open(pdf_path)
    print(f"Opening {pdf_path} with {len(doc)} pages.")
    
    saved_images = []
    
    for i in range(len(doc)):
        page = doc.load_page(i)
        pix = page.get_pixmap(dpi=150)  # Moderate DPI for readability
        output_file = os.path.join(output_dir, f"page_{i+1}.png")
        pix.save(output_file)
        saved_images.append(output_file)
        print(f"Saved {output_file}")
        
    return saved_images

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python pdf_to_images.py <pdf_path> <output_dir>")
        sys.exit(1)
        
    pdf_path = sys.argv[1]
    output_dir = sys.argv[2]
    pdf_to_images(pdf_path, output_dir)
