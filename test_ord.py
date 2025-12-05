import sys
print(f"Python version: {sys.version}")
print(f"Python path: {sys.executable}")

try:
    from ord_schema.proto import reaction_pb2
    print("✓ ord_schema imported successfully!")
except Exception as e:
    print(f"✗ Error importing ord_schema: {e}")
    print("\nInstalled packages location:")
    import site
    print(site.getsitepackages())